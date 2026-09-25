summarise_macrolide_context <- function(data) {
  fields <- c(
    "erm41_status", "erm41_T28_C28", "rrl_status", "rrl_mutation",
    "rrl_mutants_excluded_YN", "Prior_macrolide_exposure"
  )
  clr_studies <- data |>
    dplyr::filter(Drug == "CLR") |>
    dplyr::distinct(Canonical_Study_ID, .keep_all = TRUE)
  out <- list()
  for (field in fields) {
    if (!field %in% names(clr_studies)) {
      out[[field]] <- tibble::tibble(
        Variable = field, Value = "FIELD NOT AVAILABLE", n_studies = 0L,
        analysis_status = "descriptive; unavailable"
      )
      next
    }
    value <- as.character(clr_studies[[field]])
    value[is.na(value) | !nzchar(trimws(value))] <- "NR"
    out[[field]] <- tibble::tibble(Variable = field, Value = value) |>
      dplyr::count(Variable, Value, name = "n_studies") |>
      dplyr::mutate(analysis_status = "descriptive")
  }
  dplyr::bind_rows(out)
}

macrolide_moderator_feasibility <- function(data, field) {
  if (!field %in% names(data)) return(tibble::tibble(Variable = field, feasible = FALSE, reason = "field unavailable"))
  d <- data |>
    dplyr::filter(Drug == "CLR", Analysis_Level == "overall", CLR_Reading_Group == "Extended_D14") |>
    dplyr::mutate(value = as.character(.data[[field]])) |>
    dplyr::filter(!is.na(value), !grepl("^(NR|Unclear|Unresolved|Not applicable|Not estimable)$", value, ignore.case = TRUE))
  counts <- d |>
    dplyr::distinct(Canonical_Study_ID, value) |>
    dplyr::count(value, name = "n_studies")
  feasible <- dplyr::n_distinct(d$Canonical_Study_ID) >= as.integer(CONFIG$minimum_meta_regression_studies) &&
    nrow(counts) >= 2 && all(counts$n_studies >= as.integer(CONFIG$minimum_studies_per_category))
  tibble::tibble(
    Variable = field, feasible = feasible,
    eligible_studies = dplyr::n_distinct(d$Canonical_Study_ID),
    category_counts = paste(counts$value, counts$n_studies, sep = "=", collapse = "; "),
    reason = ifelse(feasible, "threshold met", "insufficient compatible independent evidence")
  )
}

