is_bmd <- function(x) grepl("broth microdilution|microplate mic|sensititre", x, ignore.case = TRUE)
is_clsi_nccLs <- function(x, y = "") grepl("CLSI|NCCLS|M24", paste(x, y), ignore.case = TRUE)

is_recent_clsi <- function(guideline_name, guideline_version) {
  x <- paste(dplyr::coalesce(as.character(guideline_name), ""),
             dplyr::coalesce(as.character(guideline_version), ""))
  older <- grepl("M24[- ]?A2|2011|2010|2009|2008|2007|2006|2005|2004|2003|2002|2001|2000",
                 x, ignore.case = TRUE)
  recent <- grepl("M24.*3(rd|rd edition)|3(rd|rd edition).*M24|M62|M24S|2018|2019|202[0-9]|203[0-9]",
                  x, ignore.case = TRUE)
  recent & !older
}

one_per_related_report_cluster <- function(data) {
  data |>
    dplyr::arrange(Related_Report_Cluster_ID, dplyr::desc(N), Endpoint_ID) |>
    dplyr::group_by(Related_Report_Cluster_ID) |>
    dplyr::slice_head(n = 1) |>
    dplyr::ungroup()
}

restriction_mask <- function(data, restriction) {
  switch(
    restriction,
    BMD_only = is_bmd(paste(data$AST_Method_Locked, data$AST_Method)),
    CLSI_NCCLS_only = is_clsi_nccLs(data$Interpretive_Criteria_Locked, data$Breakpoint_Value_Locked),
    recent_CLSI_only = is_recent_clsi(data$Guideline_Name_Locked, data$Guideline_Version_Locked),
    patient_deduplicated = grepl("first|one.*patient|non.?duplicate|deduplic", data$Patient_level_deduplication_rule, ignore.case = TRUE),
    no_overlap = grepl("no overlap|independent", data$Overlap_adjudication_decision, ignore.case = TRUE) &
      !grepl("possible|confirmed|unresolved", data$Overlap_adjudication_decision, ignore.case = TRUE),
    peer_reviewed_only = {
      if (!"Peer_Reviewed_Study_YN" %in% names(data)) return(rep(NA, nrow(data)))
      data$Peer_Reviewed_Study_YN == "Yes"
    },
    low_risk_only = tolower(data$Risk_of_Bias) == "low",
    stop("Unknown restriction: ", restriction)
  )
}

run_restriction_analysis <- function(data, drug, restriction, reading_group = NULL) {
  keep_base <- data$Drug == drug & data$Analysis_Level == "overall"
  if (!is.null(reading_group)) keep_base <- keep_base & data$CLR_Reading_Group %in% reading_group
  base <- data[keep_base %in% TRUE, , drop = FALSE]
  if (restriction == "one_per_related_report_cluster") {
    restricted <- one_per_related_report_cluster(base)
  } else {
    mask <- restriction_mask(base, restriction)
    if (all(is.na(mask))) {
      append_analysis_log(
        paste0(drug, "_", restriction), "required field unavailable", "R/N",
        nrow(base), 0, 0, "not run", "SKIPPED", "Locked database lacks a resolved field for this restriction"
      )
      return(tibble::tibble(Drug = drug, Sensitivity_label = restriction, Model = "not run",
                            Warnings = "Required locked field unavailable or entirely unresolved"))
    }
    restricted <- base[mask %in% TRUE, , drop = FALSE]
  }
  fit_binomial_multilevel_glmm(
    restricted, paste0(drug, "_", restriction), "resistant",
    sensitivity_label = restriction
  )
}

amikacin_breakpoint_audit <- function(data) {
  d <- data |>
    dplyr::filter(Drug == "AMK", Analysis_Level == "overall") |>
    dplyr::mutate(
      AMK_breakpoint_class = dplyr::case_when(
        grepl("ALIS|liposomal|inhal", Breakpoint_Context_Locked, ignore.case = TRUE) ~ "ALIS-specific",
        grepl("parenteral", Breakpoint_Context_Locked, ignore.case = TRUE) ~ "CLSI parenteral",
        grepl("author|lower", Breakpoint_Context_Locked, ignore.case = TRUE) ~ "Author-defined/lower cut-off",
        TRUE ~ "Unclear/other"
      )
    )
  d |>
    dplyr::group_by(AMK_breakpoint_class) |>
    dplyr::summarise(
      endpoints = dplyr::n(), studies = dplyr::n_distinct(Canonical_Study_ID),
      cohorts = dplyr::n_distinct(Cohort_ID), clusters = dplyr::n_distinct(Related_Report_Cluster_ID),
      N = sum(N, na.rm = TRUE), .groups = "drop"
    )
}

run_core_sensitivities <- function(data, drugs = c("AMK", "CLR", "FOX", "IPM", "LZD")) {
  restrictions <- c(
    "BMD_only", "CLSI_NCCLS_only", "recent_CLSI_only", "one_per_related_report_cluster",
    "no_overlap", "patient_deduplicated",
    "peer_reviewed_only", "low_risk_only"
  )
  out <- list()
  for (drug in drugs) for (restriction in restrictions) {
    reading <- if (drug == "CLR") "Extended_D14" else NULL
    key <- paste(drug, restriction, sep = "_")
    out[[key]] <- tryCatch(
      run_restriction_analysis(data, drug, restriction, reading),
      error = function(e) tibble::tibble(Drug = drug, Sensitivity_label = restriction,
                                         Model = "not estimable", Warnings = conditionMessage(e))
    )
  }
  dplyr::bind_rows(out)
}
