complete_sir_data <- function(data, drug) {
  d <- data |>
    dplyr::filter(
      Drug == drug, Analysis_Level == "overall",
      !is.na(S), !is.na(I), !is.na(R), !is.na(N),
      abs(S + I + R - N) < 1e-8,
      !grepl("unresolved|quarantin", dplyr::coalesce(SIR_QC, ""), ignore.case = TRUE)
    )
  append_analysis_log(
    paste0("SIR_complete_", drug),
    "overall MABC; complete and arithmetically consistent S/I/R/N",
    "S/N, I/N, R/N, and (I+R)/N", nrow(data), nrow(d),
    dplyr::n_distinct(d$Canonical_Study_ID), "eligibility", "PASS"
  )
  d
}

run_sir_analysis <- function(data, drugs = c("FOX", "IPM", "LZD")) {
  results <- list()
  coverage <- list()
  for (drug in drugs) {
    d <- complete_sir_data(data, drug)
    coverage[[drug]] <- tibble::tibble(
      Drug = drug, k_endpoints = nrow(d),
      n_independent_studies = dplyr::n_distinct(d$Canonical_Study_ID),
      n_cohorts = dplyr::n_distinct(d$Cohort_ID),
      n_related_report_clusters = dplyr::n_distinct(d$Related_Report_Cluster_ID),
      N_tested = sum(d$N, na.rm = TRUE)
    )
    for (outcome in c("susceptible", "intermediate", "resistant", "nonsusceptible")) {
      key <- paste(drug, outcome, sep = "_")
      results[[key]] <- tryCatch(
        fit_binomial_multilevel_glmm(d, key, outcome, "Complete S/I/R records"),
        error = function(e) {
          append_analysis_log(key, "complete S/I/R records", outcome, nrow(d), nrow(d),
                              dplyr::n_distinct(d$Canonical_Study_ID), "GLMM", "FAILED", conditionMessage(e))
          tibble::tibble(Drug = drug, Outcome = outcome, Model = "not estimable", Warnings = conditionMessage(e))
        }
      )
    }
  }
  list(results = dplyr::bind_rows(results), coverage = dplyr::bind_rows(coverage))
}
