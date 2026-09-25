classify_amk_breakpoint <- function(x) {
  dplyr::case_when(
    grepl("ALIS|liposomal|inhal", x, ignore.case = TRUE) ~ "ALIS-specific",
    grepl("CLSI", x, ignore.case = TRUE) & grepl("parenteral", x, ignore.case = TRUE) ~ "CLSI parenteral",
    grepl("author|lower", x, ignore.case = TRUE) ~ "Author-defined/lower cut-off",
    TRUE ~ "Unclear/other"
  )
}

run_amk_breakpoint_strata <- function(data) {
  d <- data |>
    dplyr::filter(Drug == "AMK", Analysis_Level == "overall") |>
    dplyr::mutate(AMK_breakpoint_class = classify_amk_breakpoint(as.character(Breakpoint_Context_Locked)))
  groups <- split(d, d$AMK_breakpoint_class)
  results <- lapply(names(groups), function(name) {
    g <- groups[[name]]
    enough_studies <- dplyr::n_distinct(g$Canonical_Study_ID) >=
      as.integer(CONFIG$minimum_independent_studies_for_pooling)
    if (name != "CLSI parenteral" || !enough_studies) {
      reason <- if (name == "CLSI parenteral") {
        "Evidence threshold not met"
      } else {
        "Breakpoint reporting does not define a comparable pooled subgroup"
      }
      return(tibble::tibble(
        Drug = "AMK", Outcome = "resistant", Analysis_level = "overall",
        Reading_time = "Not_CLR", Sensitivity_label = name,
        k_endpoints = nrow(g),
        n_independent_studies = dplyr::n_distinct(g$Canonical_Study_ID),
        n_cohorts = dplyr::n_distinct(g$Cohort_ID),
        n_related_report_clusters = dplyr::n_distinct(g$Related_Report_Cluster_ID),
        n_countries = count_distinct_countries(g$Country),
        R_or_events = sum(g$R, na.rm = TRUE), N_tested = sum(g$N, na.rm = TRUE),
        Pooled_estimate = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_,
        PI_lower = NA_real_, PI_upper = NA_real_, Model = "descriptive only",
        Warnings = reason, Database_SHA256 = CONFIG$locked_xlsx_sha256
      ))
    }
    fit_binomial_multilevel_glmm(g, paste0("AMK_breakpoint_", name), "resistant", name)
  })
  dplyr::bind_rows(results)
}

tigecycline_breakpoint_coverage <- function(data) {
  data |>
    dplyr::filter(Drug == "TGC", Analysis_Level == "overall") |>
    dplyr::mutate(
      breakpoint_label = dplyr::coalesce(as.character(Breakpoint_Value_Locked), "Unclear"),
      breakpoint_context = dplyr::coalesce(as.character(Breakpoint_Context_Locked), "Unclear")
    ) |>
    dplyr::group_by(breakpoint_context, breakpoint_label) |>
    dplyr::summarise(
      endpoints = dplyr::n(), studies = dplyr::n_distinct(Canonical_Study_ID),
      cohorts = dplyr::n_distinct(Cohort_ID), N = sum(N, na.rm = TRUE), .groups = "drop"
    ) |>
    dplyr::mutate(analysis_role = "breakpoint-stratified or descriptive; no universal TGC estimate")
}
