standard_result_columns <- c(
  "Drug", "Outcome", "Analysis_level", "Reading_time", "k_endpoints",
  "n_independent_studies", "n_cohorts", "n_related_report_clusters", "n_countries",
  "R_or_events", "N_tested", "Pooled_estimate", "CI_lower", "CI_upper",
  "PI_lower", "PI_upper", "Tau2_related_report", "Tau2_cohort", "Tau2_total",
  "Q", "Q_df", "Q_p", "Approx_I2", "Model", "Sensitivity_label",
  "Convergence", "Singular_fit", "Boundary_flag", "Warnings", "Database_SHA256"
)

standardize_result_table <- function(x) {
  if (is.null(x)) return(tibble::tibble())
  for (nm in setdiff(standard_result_columns, names(x))) x[[nm]] <- NA
  x[, standard_result_columns, drop = FALSE]
}

drug_evidence_coverage <- function(data) {
  data |>
    dplyr::group_by(Drug) |>
    dplyr::summarise(
      publications = dplyr::n_distinct(Canonical_Study_ID),
      study_records = dplyr::n_distinct(Canonical_Study_ID),
      cohorts = dplyr::n_distinct(Cohort_ID),
      related_report_clusters = dplyr::n_distinct(Related_Report_Cluster_ID),
      endpoints = dplyr::n(), countries = count_distinct_countries(Country),
      R = sum(R, na.rm = TRUE), N = sum(N, na.rm = TRUE), .groups = "drop"
    ) |>
    dplyr::arrange(Drug)
}

write_analysis_outputs <- function(results, file = file.path(PROJECT_ROOT, "output", "JGAR_revision_analysis_results.xlsx")) {
  check_packages(c("openxlsx"))
  wb <- openxlsx::createWorkbook()
  for (name in names(results)) {
    sheet <- substr(gsub("[^A-Za-z0-9_]+", "_", name), 1, 31)
    openxlsx::addWorksheet(wb, sheet)
    x <- results[[name]]
    if (is.null(x) || !is.data.frame(x) || !nrow(x)) x <- data.frame(Note = "No estimable result")
    openxlsx::writeDataTable(wb, sheet, x, tableStyle = "TableStyleMedium2")
    openxlsx::freezePane(wb, sheet, firstRow = TRUE)
    openxlsx::setColWidths(wb, sheet, cols = seq_len(ncol(x)), widths = "auto")
  }
  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  append_analysis_log(
    "write_analysis_outputs", "none", "all generated analysis outputs", 0, 0, 0,
    "output writer", "PASS", NA_character_, file
  )
  invisible(file)
}
