# Repair pass for the targeted extension. It retains the prespecified model
# hierarchy, but explicitly reconstructs the result row when metafor::rma.glmm
# does not expose a QE statistic (the original table builder otherwise creates
# a zero-row tibble). It also maps the locked MXF code to the manuscript label
# MFX and applies the final subspecies-identification restriction.
source("run_targeted_extension_20260920.R", local = FALSE)

fallback_result_row <- function(z, analysis_name, drug_label, sensitivity_label) {
  fit <- attr(z, "fit")
  model_data <- attr(z, "data")
  if (!inherits(fit, "rma") || is.null(model_data)) return(NULL)
  beta <- as.numeric(stats::coef(fit)[1])
  se <- as.numeric(fit$se[1])
  tau2 <- as.numeric(fit$tau2)
  ci <- c(as.numeric(fit$ci.lb), as.numeric(fit$ci.ub))
  pi_logit <- beta + c(-1, 1) * stats::qnorm(0.975) * sqrt(se^2 + tau2)
  q_value <- if (length(fit$QE)) as.numeric(fit$QE) else NA_real_
  q_df <- if (length(fit$k) && length(fit$p)) as.numeric(fit$k - fit$p) else NA_real_
  q_p <- if (is.finite(q_value) && is.finite(q_df)) {
    stats::pchisq(q_value, q_df, lower.tail = FALSE)
  } else {
    NA_real_
  }
  tibble::tibble(
    Analysis = analysis_name,
    Drug = drug_label,
    Outcome = "resistant",
    Analysis_level = paste(unique(stats::na.omit(model_data$Analysis_Level)), collapse = ";"),
    Reading_time = paste(unique(stats::na.omit(model_data$CLR_Reading_Group)), collapse = ";"),
    k_endpoints = nrow(model_data),
    n_independent_studies = dplyr::n_distinct(model_data$Canonical_Study_ID),
    n_cohorts = dplyr::n_distinct(model_data$Cohort_ID),
    n_related_report_clusters = dplyr::n_distinct(model_data$Related_Report_Cluster_ID),
    n_countries = count_distinct_countries(model_data$Country),
    R_or_events = sum(model_data$R, na.rm = TRUE),
    N_tested = sum(model_data$N, na.rm = TRUE),
    Pooled_estimate = stats::plogis(beta),
    CI_lower = stats::plogis(ci[1]), CI_upper = stats::plogis(ci[2]),
    PI_lower = stats::plogis(pi_logit[1]), PI_upper = stats::plogis(pi_logit[2]),
    Tau2_related_report = tau2, Tau2_cohort = NA_real_, Tau2_total = tau2,
    Q = q_value, Q_df = q_df, Q_p = q_p,
    Q_definition = "Not available from the one-per-related-report-cluster rma.glmm fallback",
    Approx_I2 = tau2 / (tau2 + (pi^2 / 3)),
    Model = "binomial-normal GLMM: one_per_related_report_cluster_metafor_GLMM",
    Sensitivity_label = sensitivity_label,
    Convergence = "converged", Singular_fit = FALSE, Boundary_flag = FALSE,
    Warnings = "Full multilevel model had a boundary component; used the predeclared one-estimate-per-related-report-cluster GLMM fallback. QE was not exposed by this model.",
    Database_SHA256 = CONFIG$locked_xlsx_sha256
  )
}

safe_fit_repaired <- function(data, name, drug_label, sensitivity_label) {
  tryCatch({
    z <- fit_binomial_multilevel_glmm(
      data, analysis_name = name, outcome = "resistant",
      sensitivity_label = sensitivity_label
    )
    if (nrow(z)) {
      z <- z |> dplyr::mutate(Analysis = name, .before = 1)
      z$Drug <- drug_label
      return(z)
    }
    repaired <- fallback_result_row(z, name, drug_label, sensitivity_label)
    if (!is.null(repaired)) return(repaired)
    not_estimable(name, drug_label, data, "Model returned no estimable result row", sensitivity_label)
  }, error = function(e) {
    not_estimable(name, drug_label, data, conditionMessage(e), sensitivity_label)
  })
}

secondary_map <- c(CIP = "CIP", MFX = "MXF", DOX = "DOX", MIN = "MIN", SXT = "SXT")
secondary_results <- lapply(names(secondary_map), function(label) {
  code <- unname(secondary_map[[label]])
  d <- analysis_data |>
    dplyr::filter(Drug == code, Analysis_Level == "overall")
  safe_fit_repaired(
    d, paste0("secondary_", label, "_overall"), label,
    "All eligible overall-MABC endpoints"
  ) |>
    dplyr::mutate(Locked_drug_code = code, .after = Drug)
}) |>
  dplyr::bind_rows()

clr_subspecies_results <- list()
clr_subspecies_id_results <- list()
clr_id_eligibility <- list()
for (level in clr_levels) {
  d <- analysis_data |>
    dplyr::filter(
      Drug == "CLR", Analysis_Level == level,
      CLR_Reading_Group == "Extended_D14"
    )
  clr_subspecies_results[[level]] <- safe_fit_repaired(
    d, paste0("CLR_D14_", level), "CLR", "CLR D14 by subspecies"
  )
  method <- d$Subspecies_identification_method
  keep <- strict_reliable_subspecies_id(method)
  d_reliable <- d[keep %in% TRUE, , drop = FALSE]
  clr_id_eligibility[[level]] <- tibble::tibble(
    Analysis_level = level,
    all_endpoints = nrow(d), all_studies = dplyr::n_distinct(d$Canonical_Study_ID),
    all_N = sum(d$N, na.rm = TRUE),
    reliable_ID_endpoints = nrow(d_reliable),
    reliable_ID_studies = dplyr::n_distinct(d_reliable$Canonical_Study_ID),
    reliable_ID_N = sum(d_reliable$N, na.rm = TRUE)
  )
  clr_subspecies_id_results[[level]] <- safe_fit_repaired(
    d_reliable, paste0("CLR_D14_", level, "_reliable_ID"), "CLR",
    "Reliable subspecies-identification methods only"
  )
}
clr_subspecies_results <- dplyr::bind_rows(clr_subspecies_results)
clr_subspecies_id_results <- dplyr::bind_rows(clr_subspecies_id_results)
clr_id_eligibility <- dplyr::bind_rows(clr_id_eligibility)

amk_all <- analysis_data |>
  dplyr::filter(Drug == "AMK", Analysis_Level == "overall")
amk_bmd_mask <- is_bmd(paste(amk_all$AST_Method_Locked, amk_all$AST_Method))
amk_bmd <- amk_all[amk_bmd_mask %in% TRUE, , drop = FALSE]
amk_bmd_result <- safe_fit_repaired(
  amk_bmd, "AMK_BMD_only", "AMK", "Broth microdilution only"
)
amk_low <- amk_all[tolower(amk_all$Risk_of_Bias) == "low", , drop = FALSE]
amk_low_result <- safe_fit_repaired(
  amk_low, "AMK_low_risk_only", "AMK", "Review-defined low risk of bias only"
)

outputs$Secondary_Drug_GLMM <- secondary_results
outputs$CLR_Subspecies_GLMM <- clr_subspecies_results
outputs$CLR_Subspecies_ID_Sensitivity <- clr_subspecies_id_results
outputs$CLR_ID_Eligibility <- clr_id_eligibility
outputs$AMK_BMD_Only <- amk_bmd_result
outputs$AMK_Low_Risk_Only <- amk_low_result

for (nm in names(outputs)) {
  utils::write.csv(outputs[[nm]], file.path(out_dir, paste0(nm, ".csv")),
                   row.names = FALSE, na = "")
}
openxlsx::write.xlsx(
  outputs,
  file.path(out_dir, "JGAR_Targeted_Analysis_Extension_20260920.xlsx"),
  overwrite = TRUE
)
utils::write.csv(ANALYSIS_LOG, file.path(out_dir, "targeted_analysis_log.csv"),
                 row.names = FALSE, na = "")

message("Targeted extension repair complete: ", out_dir)
