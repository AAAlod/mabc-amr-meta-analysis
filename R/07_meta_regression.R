fit_binomial_meta_regression <- function(data, moderator, analysis_name, moderator_label = moderator) {
  check_packages(c("lme4", "dplyr", "tibble"))
  if (!moderator %in% names(data)) stop("Moderator field is missing: ", moderator)
  d <- data |>
    dplyr::filter(!is.na(R), !is.na(N), N > 0, R >= 0, R <= N, !is.na(.data[[moderator]]))
  if (dplyr::n_distinct(d$Canonical_Study_ID) < as.integer(CONFIG$minimum_meta_regression_studies)) {
    stop("Insufficient independent studies for meta-regression: ", analysis_name)
  }
  d$events <- as.numeric(d$R)
  d$nonevents <- as.numeric(d$N - d$R)
  structures <- random_structure_candidates(d)
  if (!length(structures)) stop("No estimable random-effects structure for ", analysis_name)
  structure_name <- names(structures)[1]
  f <- stats::as.formula(paste0("cbind(events, nonevents) ~ ", moderator, " + ", structures[[1]]))
  attempt <- fit_glmer_with_optimizers(f, d)
  selected <- attempt$selected
  fallback_note <- character()
  if (is.null(selected) && structure_name == "cluster_plus_cohort") {
    converged <- Filter(function(z) !z$failed && is.null(z$convergence_messages), attempt$attempts)
    boundary_groups <- unique(unlist(lapply(converged, `[[`, "boundary_groups")))
    reduced_structure <- if ("Cohort_ID" %in% boundary_groups && !("Related_Report_Cluster_ID" %in% boundary_groups)) {
      "(1 | Related_Report_Cluster_ID)"
    } else if ("Related_Report_Cluster_ID" %in% boundary_groups && !("Cohort_ID" %in% boundary_groups)) {
      "(1 | Cohort_ID)"
    } else {
      NA_character_
    }
    if (!is.na(reduced_structure)) {
      reduced_formula <- stats::as.formula(paste0("cbind(events, nonevents) ~ ", moderator, " + ", reduced_structure))
      reduced_attempt <- fit_glmer_with_optimizers(reduced_formula, d)
      if (!is.null(reduced_attempt$selected)) {
        selected <- reduced_attempt$selected
        structure_name <- if (grepl("Related", reduced_structure)) "cluster_only_after_zero_cohort" else "cohort_only_after_zero_cluster"
        fallback_note <- "Removed a stably near-zero variance component after full-model checks"
      }
    }
  }
  metafor_fallback <- FALSE
  model_data <- d
  if (is.null(selected)) {
    model_data <- one_per_report_cluster_data(d)
    if (dplyr::n_distinct(model_data$Canonical_Study_ID) < as.integer(CONFIG$minimum_meta_regression_studies)) {
      stop("Meta-regression full model failed and the one-per-related-report-cluster fallback has insufficient independent information: ", analysis_name)
    }
    moderator_formula <- stats::as.formula(paste0("~ ", moderator))
    fallback <- capture_warnings(metafor::rma.glmm(
      measure = "PLO", xi = events, ni = N, mods = moderator_formula,
      data = model_data, model = "UM.RS", method = "ML"
    ))
    if (inherits(fallback$value, "captured_error")) {
      stop(
        "Meta-regression full model and one-per-related-report-cluster fallback both failed for ",
        analysis_name, ": ", fallback$value$error
      )
    }
    fit <- fallback$value
    coefficients <- stats::coef(fit)
    moderator_index <- which(names(coefficients) != "intrcpt")
    if (length(moderator_index) != 1L) {
      stop("Could not uniquely identify the moderator coefficient in fallback model: ", analysis_name)
    }
    beta <- as.numeric(coefficients[moderator_index])
    se <- sqrt(diag(stats::vcov(fit)))[moderator_index]
    residual_tau2 <- as.numeric(fit$tau2)
    structure_name <- "one_per_related_report_cluster_metafor_GLMM"
    fallback_note <- c(
      fallback_note,
      "Used the predeclared one-estimate-per-related-report-cluster meta-regression fallback"
    )
    warning_text <- paste(unique(c(fallback$warnings, fallback_note)), collapse = " | ")
    metafor_fallback <- TRUE
  } else {
    fit <- selected$fit
    beta <- lme4::fixef(fit)[moderator]
    se <- sqrt(stats::vcov(fit)[moderator, moderator])
    vc <- as.data.frame(lme4::VarCorr(fit))
    residual_tau2 <- sum(vc$vcov, na.rm = TRUE)
    warning_text <- paste(unique(c(selected$warnings, selected$convergence_messages, fallback_note)), collapse = " | ")
  }
  z <- beta / se
  result <- tibble::tibble(
    Analysis = analysis_name, Moderator = moderator_label,
    eligible_endpoints = nrow(model_data), eligible_studies = dplyr::n_distinct(model_data$Canonical_Study_ID),
    coefficient_log_odds = beta, SE = se,
    CI_lower = beta - stats::qnorm(0.975) * se,
    CI_upper = beta + stats::qnorm(0.975) * se,
    P_value = 2 * stats::pnorm(abs(z), lower.tail = FALSE),
    residual_tau2 = residual_tau2,
    Model = paste0("binomial-normal GLMM meta-regression: ", structure_name),
    Convergence = "converged", Warnings = ifelse(nzchar(warning_text), warning_text, NA_character_),
    Database_SHA256 = CONFIG$locked_xlsx_sha256
  )
  append_analysis_log(
    analysis_name, paste0("nonmissing moderator: ", moderator), moderator_label,
    nrow(data), nrow(model_data), dplyr::n_distinct(model_data$Canonical_Study_ID), result$Model,
    result$Convergence, result$Warnings
  )
  attr(result, "fit") <- fit
  attr(result, "data") <- model_data
  attr(result, "used_fallback") <- metafor_fallback || length(fallback_note) > 0
  result
}

sampling_midpoint_data <- function(data, drug, analysis_level = "overall", reading_group = NULL) {
  if (!"Sampling_midpoint" %in% names(data)) stop("Sampling_midpoint is absent from locked study covariates")
  keep <- data$Drug == drug & data$Analysis_Level == analysis_level
  if (!is.null(reading_group)) keep <- keep & data$CLR_Reading_Group %in% reading_group
  d <- data[keep, , drop = FALSE]
  d$Sampling_midpoint_numeric <- suppressWarnings(as.numeric(d$Sampling_midpoint))
  d <- d[!is.na(d$Sampling_midpoint_numeric), , drop = FALSE]
  if (nrow(d)) d$Sampling_midpoint_centered <- d$Sampling_midpoint_numeric - mean(d$Sampling_midpoint_numeric)
  d
}

run_temporal_meta_regression <- function(data, drug, reading_group = NULL) {
  d <- sampling_midpoint_data(data, drug, "overall", reading_group)
  fit_binomial_meta_regression(
    d, "Sampling_midpoint_centered", paste0("temporal_midpoint_", drug),
    "sampling-period midpoint (calendar year; centered)"
  )
}
