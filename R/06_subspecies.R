massiliense_composition_data <- function(data) {
  needed <- c("Subspecies_massiliense_N", "Subspecies_typed_N")
  missing <- setdiff(needed, names(data))
  if (length(missing)) stop("Subspecies composition fields missing: ", paste(missing, collapse = ", "))
  data |>
    dplyr::filter(Drug == "CLR", Analysis_Level == "overall", CLR_Reading_Group == "Extended_D14") |>
    dplyr::mutate(
      Subspecies_massiliense_N = suppressWarnings(as.numeric(Subspecies_massiliense_N)),
      Subspecies_typed_N = suppressWarnings(as.numeric(Subspecies_typed_N)),
      massiliense_proportion = Subspecies_massiliense_N / Subspecies_typed_N,
      massiliense_per_10pp = massiliense_proportion / 0.10
    ) |>
    dplyr::filter(
      !is.na(massiliense_proportion), is.finite(massiliense_proportion),
      Subspecies_typed_N > 0, massiliense_proportion >= 0, massiliense_proportion <= 1
    )
}

strict_reliable_subspecies_id <- function(x) {
  z <- tolower(trimws(as.character(x)))
  z[is.na(z)] <- ""
  genome_or_multilocus <- grepl(
    "whole[ -]?genome|\\bwgs\\b|multilocus|\\bmlsa\\b", z, perl = TRUE
  )
  seca1_sequencing <- grepl("seca1", z) & grepl("sequenc", z)
  paired_rpob <- grepl("\\brpob\\b", z, perl = TRUE) &
    grepl("hsp65|seca1", z)
  validated_pcr <- grepl(
    "validated.*(subspecies|subsp).*pcr|subspecies[- ]specific.*pcr",
    z, perl = TRUE
  )
  other_discriminating_sequencing <- grepl(
    "(subspecies|subsp).*(sequenc)", z, perl = TRUE
  ) & grepl("distinguish|differentiat|three", z)
  uncertain <- grepl(
    "historical|phenotyp|unclear|not reported|^nr$|ambiguous|m[.] abscessus only",
    z, perl = TRUE
  )
  (genome_or_multilocus | seca1_sequencing | paired_rpob |
     validated_pcr | other_discriminating_sequencing) & !uncertain
}

reliable_subspecies_identification <- strict_reliable_subspecies_id

run_subspecies_composition_analysis <- function(data) {
  eligible <- massiliense_composition_data(data)
  missing_summary <- tibble::tibble(
    eligible_endpoints = nrow(eligible),
    eligible_studies = dplyr::n_distinct(eligible$Canonical_Study_ID),
    all_CLR_D14_overall = nrow(dplyr::filter(data, Drug == "CLR", Analysis_Level == "overall", CLR_Reading_Group == "Extended_D14")),
    moderator_definition = "Subspecies_massiliense_N / Subspecies_typed_N; coefficient per 10 percentage points"
  )
  primary <- fit_binomial_meta_regression(
    eligible, moderator = "massiliense_per_10pp",
    analysis_name = "CLR_D14_massiliense_composition",
    moderator_label = "massiliense proportion per 10 percentage points"
  )
  id_field <- "Subspecies_identification_method"
  sensitivity <- NULL
  if (id_field %in% names(eligible)) {
    reliable <- eligible[reliable_subspecies_identification(as.character(eligible[[id_field]])), , drop = FALSE]
    if (dplyr::n_distinct(reliable$Canonical_Study_ID) >= as.integer(CONFIG$minimum_meta_regression_studies)) {
      sensitivity <- fit_binomial_meta_regression(
        reliable, moderator = "massiliense_per_10pp",
        analysis_name = "CLR_D14_massiliense_composition_reliable_ID",
        moderator_label = "massiliense proportion per 10 percentage points; reliable identification restriction"
      )
    }
  }
  list(eligibility = missing_summary, primary = primary, reliable_id = sensitivity, data = eligible)
}
