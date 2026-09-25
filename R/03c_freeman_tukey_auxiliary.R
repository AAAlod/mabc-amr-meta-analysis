# Correct back-transformation for the Freeman–Tukey auxiliary sensitivity model.
# This definition intentionally overrides the compatibility implementation in 03b.
fit_freeman_tukey_auxiliary <- function(data, analysis_name) {
  check_packages(c("metafor", "dplyr", "tibble"))
  d <- data |>
    dplyr::filter(!is.na(R), !is.na(N), N > 0, R >= 0, R <= N)
  if (dplyr::n_distinct(d$Canonical_Study_ID) < as.integer(CONFIG$minimum_independent_studies_for_pooling)) {
    stop("Insufficient evidence for Freeman-Tukey auxiliary check: ", analysis_name)
  }
  es <- metafor::escalc(measure = "PFT", xi = R, ni = N, data = d)
  fit <- metafor::rma.uni(yi, vi, data = es, method = "REML")
  pred <- predict(fit, transf = metafor::transf.ipft.hm, targs = list(ni = d$N))
  result <- tibble::tibble(
    Drug = paste(unique(d$Drug), collapse = ";"), Outcome = "resistant",
    Analysis_level = paste(unique(d$Analysis_Level), collapse = ";"),
    Reading_time = paste(unique(stats::na.omit(d$CLR_Reading_Group)), collapse = ";"),
    k_endpoints = nrow(d), n_independent_studies = dplyr::n_distinct(d$Canonical_Study_ID),
    n_cohorts = dplyr::n_distinct(d$Cohort_ID),
    n_related_report_clusters = dplyr::n_distinct(d$Related_Report_Cluster_ID),
    n_countries = count_distinct_countries(d$Country), R_or_events = sum(d$R), N_tested = sum(d$N),
    Pooled_estimate = as.numeric(pred$pred), CI_lower = as.numeric(pred$ci.lb), CI_upper = as.numeric(pred$ci.ub),
    PI_lower = as.numeric(pred$pi.lb), PI_upper = as.numeric(pred$pi.ub),
    Tau2_related_report = NA_real_, Tau2_cohort = NA_real_, Tau2_total = fit$tau2,
    Q = fit$QE, Q_df = fit$k - fit$p, Q_p = fit$QEp,
    Approx_I2 = fit$I2 / 100,
    Model = "Freeman-Tukey random-effects auxiliary check",
    Sensitivity_label = "Auxiliary only", Convergence = "completed",
    Singular_fit = NA, Boundary_flag = fit$tau2 < 1e-8, Warnings = NA_character_,
    Database_SHA256 = CONFIG$locked_xlsx_sha256
  )
  append_analysis_log(
    analysis_name, "Freeman-Tukey auxiliary check", "R/N", nrow(data), nrow(d),
    dplyr::n_distinct(d$Canonical_Study_ID), result$Model, "completed"
  )
  result
}
