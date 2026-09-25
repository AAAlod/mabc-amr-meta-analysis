capture_warnings <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) structure(list(error = conditionMessage(e)), class = "captured_error")),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { warnings <<- c(warnings, conditionMessage(m)); invokeRestart("muffleMessage") }
  )
  list(value = value, warnings = unique(warnings))
}

assess_glmer_fit <- function(fit, warnings = character()) {
  failed <- inherits(fit, "captured_error")
  convergence_messages <- if (!failed) fit@optinfo$conv$lme4$messages else fit$error
  singular <- if (!failed) lme4::isSingular(fit, tol = 1e-5) else NA
  vc <- if (!failed) as.data.frame(lme4::VarCorr(fit)) else data.frame(grp = character(), vcov = numeric())
  boundary_groups <- if (!failed && nrow(vc)) as.character(vc$grp[vc$vcov < 1e-5]) else character()
  list(
    fit = fit, warnings = warnings, failed = failed,
    convergence_messages = convergence_messages, singular = singular,
    boundary_groups = unique(boundary_groups), vc = vc
  )
}

fit_glmer_with_optimizers <- function(formula, data) {
  optimizers <- c("bobyqa", "nloptwrap")
  attempts <- list()
  for (optimizer in optimizers) {
    ans <- capture_warnings(lme4::glmer(
      formula, data = data, family = stats::binomial(link = "logit"),
      control = lme4::glmerControl(
        optimizer = optimizer, calc.derivs = TRUE,
        optCtrl = if (optimizer == "bobyqa") list(maxfun = 2e5) else list(maxeval = 2e5)
      )
    ))
    attempts[[optimizer]] <- assess_glmer_fit(ans$value, ans$warnings)
    a <- attempts[[optimizer]]
    if (!a$failed && is.null(a$convergence_messages) && !isTRUE(a$singular) &&
        !length(a$boundary_groups)) {
      return(list(selected = a, attempts = attempts, optimizer = optimizer))
    }
  }
  list(selected = NULL, attempts = attempts, optimizer = NA_character_)
}

one_per_report_cluster_data <- function(data) {
  data |>
    dplyr::arrange(Related_Report_Cluster_ID, dplyr::desc(N), Endpoint_ID) |>
    dplyr::group_by(Related_Report_Cluster_ID) |>
    dplyr::slice_head(n = 1) |>
    dplyr::ungroup()
}

grouping_partitions_equivalent <- function(data) {
  pairs <- data |>
    dplyr::distinct(Related_Report_Cluster_ID, Cohort_ID)
  n_cluster <- dplyr::n_distinct(data$Related_Report_Cluster_ID)
  n_cohort <- dplyr::n_distinct(data$Cohort_ID)
  nrow(pairs) == n_cluster && nrow(pairs) == n_cohort
}

random_structure_candidates <- function(data) {
  n_cluster <- dplyr::n_distinct(data$Related_Report_Cluster_ID)
  n_cohort <- dplyr::n_distinct(data$Cohort_ID)
  same_partition <- grouping_partitions_equivalent(data)
  candidates <- list()
  if (n_cluster >= 2 && n_cohort >= 2 && !same_partition) {
    candidates[["cluster_plus_cohort"]] <- "(1 | Related_Report_Cluster_ID) + (1 | Cohort_ID)"
  } else if (n_cluster >= 2) {
    candidates[["cluster_only"]] <- "(1 | Related_Report_Cluster_ID)"
  } else if (n_cohort >= 2) {
    candidates[["cohort_only"]] <- "(1 | Cohort_ID)"
  }
  candidates
}

fit_binomial_multilevel_glmm <- function(data, analysis_name, outcome = "resistant",
                                         sensitivity_label = "Primary all eligible") {
  check_packages(c("lme4", "metafor", "dplyr", "tibble"))
  event_column <- switch(
    outcome,
    resistant = "R", susceptible = "S", intermediate = "I",
    nonsusceptible = "NS", stop("Unsupported outcome: ", outcome)
  )
  d <- data
  if (outcome == "nonsusceptible") d$NS <- d$I + d$R
  keep <- !is.na(d[[event_column]]) & !is.na(d$N) & d$N > 0 & d[[event_column]] >= 0 & d[[event_column]] <= d$N
  d <- d[keep, , drop = FALSE]
  if (!nrow(d)) stop("No valid data for ", analysis_name, " / ", outcome)
  min_studies <- as.integer(CONFIG$minimum_independent_studies_for_pooling)
  if (dplyr::n_distinct(d$Canonical_Study_ID) < min_studies) {
    stop("Insufficient independent studies for promoted pooled analysis: ", analysis_name)
  }
  d$events <- as.numeric(d[[event_column]])
  d$nonevents <- as.numeric(d$N - d$events)
  n_cluster <- dplyr::n_distinct(d$Related_Report_Cluster_ID)
  n_cohort <- dplyr::n_distinct(d$Cohort_ID)
  same_partition <- grouping_partitions_equivalent(d)
  full_supported <- n_cluster >= 2 && n_cohort >= 2 && !same_partition
  initial_structure <- if (full_supported) {
    "(1 | Related_Report_Cluster_ID) + (1 | Cohort_ID)"
  } else if (n_cluster >= 2) {
    "(1 | Related_Report_Cluster_ID)"
  } else if (n_cohort >= 2) {
    "(1 | Cohort_ID)"
  } else {
    stop("No estimable random-effects structure for ", analysis_name)
  }

  attempts <- list()
  primary_formula <- stats::as.formula(paste0("cbind(events, nonevents) ~ 1 + ", initial_structure))
  primary_attempt <- fit_glmer_with_optimizers(primary_formula, d)
  attempts$initial <- primary_attempt$attempts
  selected <- primary_attempt$selected
  selected_structure <- if (full_supported) "cluster_plus_cohort" else if (grepl("Related", initial_structure)) "cluster_only" else "cohort_only"
  fallback_note <- character()

  if (is.null(selected) && full_supported) {
    converged_initial <- Filter(
      function(z) !z$failed && is.null(z$convergence_messages),
      primary_attempt$attempts
    )
    boundary_groups <- unique(unlist(lapply(converged_initial, `[[`, "boundary_groups")))
    if (length(boundary_groups)) {
      keep_structure <- if ("Cohort_ID" %in% boundary_groups && !("Related_Report_Cluster_ID" %in% boundary_groups)) {
        "(1 | Related_Report_Cluster_ID)"
      } else if ("Related_Report_Cluster_ID" %in% boundary_groups && !("Cohort_ID" %in% boundary_groups)) {
        "(1 | Cohort_ID)"
      } else {
        NA_character_
      }
      if (!is.na(keep_structure)) {
        reduced_formula <- stats::as.formula(paste0("cbind(events, nonevents) ~ 1 + ", keep_structure))
        reduced_attempt <- fit_glmer_with_optimizers(reduced_formula, d)
        attempts$zero_variance_reduction <- reduced_attempt$attempts
        if (!is.null(reduced_attempt$selected)) {
          selected <- reduced_attempt$selected
          selected_structure <- if (grepl("Related", keep_structure)) "cluster_only_after_zero_cohort" else "cohort_only_after_zero_cluster"
          fallback_note <- c(fallback_note, "Removed a stably near-zero variance component after full-model checks")
        }
      }
    }
  }

  metafor_fallback <- FALSE
  if (is.null(selected)) {
    reduced_data <- one_per_report_cluster_data(d)
    if (dplyr::n_distinct(reduced_data$Canonical_Study_ID) < min_studies) {
      stop("Full GLMM failed and the one-per-related-report-cluster fallback has insufficient independent information: ", analysis_name)
    }
    fallback <- capture_warnings(metafor::rma.glmm(
      measure = "PLO", xi = events, ni = N, data = reduced_data,
      model = "UM.RS", method = "ML"
    ))
    if (inherits(fallback$value, "captured_error")) {
      stop("Full GLMM and one-per-related-report-cluster fallback both failed for ", analysis_name,
           ": ", fallback$value$error)
    }
    fit <- fallback$value
    metafor_fallback <- TRUE
    selected_structure <- "one_per_related_report_cluster_metafor_GLMM"
    fallback_note <- c(fallback_note, "Used the predeclared one-estimate-per-related-report-cluster GLMM fallback")
    beta <- as.numeric(stats::coef(fit)[1])
    se <- as.numeric(fit$se[1])
    tau_cluster <- as.numeric(fit$tau2)
    tau_cohort <- NA_real_
    tau_total <- tau_cluster
    ci <- c(fit$ci.lb, fit$ci.ub)
    pi_logit <- beta + c(-1, 1) * stats::qnorm(0.975) * sqrt(se^2 + tau_total)
    q_value <- as.numeric(fit$QE)
    q_df <- as.numeric(fit$k - fit$p)
    warning_text <- paste(unique(c(fallback$warnings, fallback_note)), collapse = " | ")
    model_data <- reduced_data
    singular_flag <- FALSE
    boundary_flag <- FALSE
  } else {
    fit <- selected$fit
    beta <- unname(lme4::fixef(fit)[1])
    se <- sqrt(stats::vcov(fit)[1, 1])
    vc <- as.data.frame(lme4::VarCorr(fit))
    tau_cluster <- sum(vc$vcov[vc$grp == "Related_Report_Cluster_ID"], na.rm = TRUE)
    tau_cohort <- sum(vc$vcov[vc$grp == "Cohort_ID"], na.rm = TRUE)
    tau_total <- tau_cluster + tau_cohort
    ci <- beta + c(-1, 1) * stats::qnorm(0.975) * se
    pi_logit <- beta + c(-1, 1) * stats::qnorm(0.975) * sqrt(se^2 + tau_total)
    pearson <- stats::residuals(fit, type = "pearson")
    q_value <- sum(pearson^2, na.rm = TRUE)
    q_df <- max(length(pearson) - length(lme4::fixef(fit)), 1)
    warning_text <- paste(unique(c(selected$warnings, selected$convergence_messages, fallback_note)), collapse = " | ")
    model_data <- d
    singular_flag <- isTRUE(selected$singular)
    boundary_flag <- length(selected$boundary_groups) > 0
  }
  result <- tibble::tibble(
    Drug = paste(unique(d$Drug), collapse = ";"), Outcome = outcome,
    Analysis_level = paste(unique(d$Analysis_Level), collapse = ";"),
    Reading_time = paste(unique(stats::na.omit(d$CLR_Reading_Group)), collapse = ";"),
    k_endpoints = nrow(model_data), n_independent_studies = dplyr::n_distinct(model_data$Canonical_Study_ID),
    n_cohorts = dplyr::n_distinct(model_data$Cohort_ID),
    n_related_report_clusters = dplyr::n_distinct(model_data$Related_Report_Cluster_ID),
    n_countries = count_distinct_countries(model_data$Country), R_or_events = sum(model_data$events), N_tested = sum(model_data$N),
    Pooled_estimate = stats::plogis(beta), CI_lower = stats::plogis(ci[1]), CI_upper = stats::plogis(ci[2]),
    PI_lower = stats::plogis(pi_logit[1]), PI_upper = stats::plogis(pi_logit[2]),
    Tau2_related_report = tau_cluster, Tau2_cohort = tau_cohort, Tau2_total = tau_total,
    Q = q_value, Q_df = q_df, Q_p = stats::pchisq(q_value, q_df, lower.tail = FALSE),
    Q_definition = "Pearson residual sum of squares from the binomial GLMM",
    Approx_I2 = tau_total / (tau_total + (pi^2 / 3)),
    Model = paste0("binomial-normal GLMM: ", selected_structure), Sensitivity_label = sensitivity_label,
    Convergence = "converged",
    Singular_fit = singular_flag, Boundary_flag = boundary_flag,
    Warnings = ifelse(nzchar(warning_text), warning_text, NA_character_),
    Database_SHA256 = CONFIG$locked_xlsx_sha256
  )
  append_analysis_log(
    analysis_name, sensitivity_label, outcome, nrow(data), nrow(d),
    dplyr::n_distinct(model_data$Canonical_Study_ID), result$Model, result$Convergence,
    result$Warnings, NA_character_
  )
  attr(result, "fit") <- fit
  attr(result, "data") <- model_data
  attr(result, "attempts") <- attempts
  attr(result, "used_fallback") <- metafor_fallback || length(fallback_note) > 0
  result
}

run_primary_glmm <- function(data, drug, analysis_level = "overall", reading_group = NULL,
                             sensitivity_label = "Primary all eligible") {
  keep <- data$Drug == drug & data$Analysis_Level == analysis_level
  if (!is.null(reading_group)) keep <- keep & data$CLR_Reading_Group %in% reading_group
  d <- filter_with_log(
    data, keep, paste0("primary_", drug),
    paste0("Drug=", drug, "; Analysis_Level=", analysis_level,
           if (!is.null(reading_group)) paste0("; Reading_Group=", paste(reading_group, collapse = ",")) else ""),
    "R/N"
  )
  fit_binomial_multilevel_glmm(d, paste0("primary_", drug), "resistant", sensitivity_label)
}
