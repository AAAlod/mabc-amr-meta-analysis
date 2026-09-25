classify_clarithromycin_exact_day <- function(data) {
  column_or_empty <- function(name) {
    if (name %in% names(data)) {
      dplyr::coalesce(as.character(data[[name]]), "")
    } else {
      rep("", nrow(data))
    }
  }
  raw <- paste(column_or_empty("CLR_Exact_Read_Day_Locked"),
               column_or_empty("Read_Day"))
  normalized <- tolower(column_or_empty("CLR_Read_Day_Normalized"))
  dplyr::case_when(
    grepl("72\\s*(h|hour)", raw, ignore.case = TRUE) ~ "72 h",
    normalized == "d3" ~ "D3",
    normalized == "d4" ~ "D4",
    normalized == "d5" ~ "D5",
    normalized == "d7" ~ "D7",
    normalized == "d14" ~ "D14",
    normalized == "d21" ~ "D21",
    TRUE ~ "Unspecified"
  )
}

clarithromycin_read_day_coverage <- function(data) {
  exact_levels <- c("D3", "72 h", "D4", "D5", "D7", "D14", "D21", "Unspecified")
  data |>
    dplyr::filter(Drug == "CLR") |>
    dplyr::mutate(
      exact_read_day = factor(classify_clarithromycin_exact_day(dplyr::pick(dplyr::everything())),
                              levels = exact_levels)
    ) |>
    dplyr::group_by(exact_read_day) |>
    dplyr::summarise(
      publications = dplyr::n_distinct(Canonical_Study_ID),
      cohorts = dplyr::n_distinct(Cohort_ID),
      endpoints = dplyr::n(),
      related_report_clusters = dplyr::n_distinct(Related_Report_Cluster_ID),
      N = sum(N, na.rm = TRUE), .groups = "drop"
    ) |>
    tidyr::complete(exact_read_day = factor(exact_levels, levels = exact_levels),
                    fill = list(publications = 0L, cohorts = 0L, endpoints = 0L,
                                related_report_clusters = 0L, N = 0))
}

clarithromycin_paired_cohort_data <- function(data, early_days = c("D3", "72 h", "D4", "D5"),
                                              analysis_label = "Primary D3-D5") {
  d <- data |>
    dplyr::mutate(exact_read_day = classify_clarithromycin_exact_day(dplyr::pick(dplyr::everything()))) |>
    dplyr::filter(
      Drug == "CLR", Analysis_Level == "overall", !is.na(R), !is.na(N), N > 0,
      exact_read_day %in% c(early_days, "D14")
    ) |>
    dplyr::mutate(
      period = ifelse(exact_read_day == "D14", "D14", "Early"),
      early_priority = match(exact_read_day, c("D3", "72 h", "D4", "D5", "D14")),
      proportion = R / N
    ) |>
    dplyr::arrange(Cohort_ID, period, early_priority, Endpoint_ID) |>
    dplyr::group_by(Cohort_ID, period) |>
    dplyr::slice_head(n = 1) |>
    dplyr::ungroup()
  pairs <- d |>
    dplyr::select(Canonical_Study_ID, Cohort_ID, Related_Report_Cluster_ID, period,
                  Endpoint_ID, exact_read_day, R, N, proportion) |>
    tidyr::pivot_wider(
      names_from = period,
      values_from = c(Endpoint_ID, exact_read_day, R, N, proportion),
      names_sep = "_"
    ) |>
    dplyr::filter(!is.na(proportion_Early), !is.na(proportion_D14)) |>
    dplyr::mutate(difference_D14_minus_early = proportion_D14 - proportion_Early)
  append_analysis_log(
    "CLR_paired_cohort_descriptive",
    paste0("same cohort; ", analysis_label, "; early=", paste(early_days, collapse = "/"), "; extended=D14"),
    "D14 minus early resistance-proportion difference", nrow(data), nrow(pairs),
    dplyr::n_distinct(pairs$Canonical_Study_ID), "descriptive paired-cohort comparison", "PASS"
  )
  pairs
}

summarise_clarithromycin_pairs <- function(pairs) {
  if (!nrow(pairs)) return(tibble::tibble(n_pairs = 0L))
  tibble::tibble(
    n_pairs = nrow(pairs),
    median_difference = stats::median(pairs$difference_D14_minus_early, na.rm = TRUE),
    q1_difference = stats::quantile(pairs$difference_D14_minus_early, 0.25, na.rm = TRUE, names = FALSE),
    q3_difference = stats::quantile(pairs$difference_D14_minus_early, 0.75, na.rm = TRUE, names = FALSE),
    min_difference = min(pairs$difference_D14_minus_early, na.rm = TRUE),
    max_difference = max(pairs$difference_D14_minus_early, na.rm = TRUE)
  )
}

run_clarithromycin_analysis <- function(data) {
  coverage <- clarithromycin_read_day_coverage(data)
  d14 <- run_primary_glmm(data, "CLR", "overall", "Extended_D14", "Primary CLR D14")
  early_primary <- tryCatch(
    run_primary_glmm(data, "CLR", "overall", c("Early_D3", "Early_D4_D5"), "Primary early reading D3-D5"),
    error = function(e) tibble::tibble(Drug = "CLR", Outcome = "resistant", Model = "not estimable", Warnings = conditionMessage(e))
  )
  d3_72h <- tryCatch(
    run_primary_glmm(data, "CLR", "overall", "Early_D3", "D3 or explicit 72-hour sensitivity"),
    error = function(e) tibble::tibble(Drug = "CLR", Outcome = "resistant", Model = "not estimable", Warnings = conditionMessage(e))
  )
  pairs_primary <- clarithromycin_paired_cohort_data(
    data, c("D3", "72 h", "D4", "D5"), "Primary early definition D3-D5"
  )
  pairs_d3_72h <- clarithromycin_paired_cohort_data(
    data, c("D3", "72 h"), "D3/72-hour sensitivity"
  )
  list(
    coverage = coverage,
    pooled = dplyr::bind_rows(d14, early_primary, d3_72h),
    pairs = pairs_primary,
    pair_summary = summarise_clarithromycin_pairs(pairs_primary),
    pairs_d3_72h = pairs_d3_72h,
    pair_summary_d3_72h = summarise_clarithromycin_pairs(pairs_d3_72h)
  )
}
