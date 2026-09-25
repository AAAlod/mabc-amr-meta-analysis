fit_legacy_logit_reml_cr2 <- function(data, analysis_name, sensitivity_label = "Legacy logit-REML/CR2") {
  check_packages(c("metafor", "clubSandwich", "dplyr", "tibble"))
  d <- data |>
    dplyr::filter(!is.na(R), !is.na(N), N > 0, R >= 0, R <= N)
  if (dplyr::n_distinct(d$Canonical_Study_ID) < as.integer(CONFIG$minimum_independent_studies_for_pooling)) {
    stop("Insufficient evidence for legacy sensitivity model: ", analysis_name)
  }
  # The 0.5 correction is confined to this legacy logit sensitivity model.
  es <- metafor::escalc(measure = "PLO", xi = R, ni = N, data = d, add = 0.5, to = "only0")
  warnings <- character()
  fit <- withCallingHandlers(
    metafor::rma.mv(
      yi, vi, random = ~ 1 | Related_Report_Cluster_ID/Cohort_ID,
      method = "REML", data = es
    ),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }
  )
  robust <- clubSandwich::coef_test(fit, vcov = "CR2", cluster = es$Related_Report_Cluster_ID, test = "Satterthwaite")
  pred <- predict(fit, transf = stats::plogis)
  result <- tibble::tibble(
    Drug = paste(unique(d$Drug), collapse = ";"), Outcome = "resistant",
    Analysis_level = paste(unique(d$Analysis_Level), collapse = ";"),
    Reading_time = paste(unique(stats::na.omit(d$CLR_Reading_Group)), collapse = ";"),
    k_endpoints = nrow(d), n_independent_studies = dplyr::n_distinct(d$Canonical_Study_ID),
    n_cohorts = dplyr::n_distinct(d$Cohort_ID),
    n_related_report_clusters = dplyr::n_distinct(d$Related_Report_Cluster_ID),
    n_countries = count_distinct_countries(d$Country), R_or_events = sum(d$R), N_tested = sum(d$N),
    Pooled_estimate = pred$pred, CI_lower = pred$ci.lb, CI_upper = pred$ci.ub,
    PI_lower = pred$pi.lb, PI_upper = pred$pi.ub,
    Tau2_related_report = fit$sigma2[1], Tau2_cohort = ifelse(length(fit$sigma2) > 1, fit$sigma2[2], NA_real_),
    Tau2_total = sum(fit$sigma2), Q = fit$QE, Q_df = fit$k - fit$p, Q_p = fit$QEp,
    Approx_I2 = sum(fit$sigma2) / (sum(fit$sigma2) + (pi^2 / 3)),
    Model = "multilevel logit-REML with CR2/Satterthwaite inference",
    Sensitivity_label = sensitivity_label, Convergence = "converged",
    Singular_fit = NA, Boundary_flag = any(fit$sigma2 < 1e-8),
    Warnings = paste(unique(warnings), collapse = " | "), Database_SHA256 = CONFIG$locked_xlsx_sha256,
    CR2_p_value = robust$p_Satt[1], CR2_df = robust$df_Satt[1]
  )
  append_analysis_log(
    analysis_name, "legacy sensitivity; 0.5 applied only to zero/all-event logit cells",
    "R/N", nrow(data), nrow(d), dplyr::n_distinct(d$Canonical_Study_ID),
    result$Model, result$Convergence, result$Warnings
  )
  result
}
