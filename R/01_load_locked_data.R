load_locked_data <- function() {
  check_packages(c("readxl", "dplyr", "digest"))
  locked_path <- file.path(PROJECT_ROOT, CONFIG$locked_xlsx)
  if (!file.exists(locked_path)) stop("Locked database not found: ", locked_path)
  observed_hash <- digest::digest(file = locked_path, algo = "sha256", serialize = FALSE)
  if (!identical(tolower(observed_hash), tolower(CONFIG$locked_xlsx_sha256))) {
    stop("Locked database SHA-256 mismatch. Expected ", CONFIG$locked_xlsx_sha256,
         "; observed ", observed_hash, ". No analysis was run.")
  }
  needed <- c("Analysis_Endpoints", "Study_Mapping", "Study_Covariates", "Risk_of_Bias", "Publication_Status")
  sheets <- readxl::excel_sheets(locked_path)
  missing_sheets <- setdiff(needed, sheets)
  if (length(missing_sheets)) stop("Locked workbook is missing sheets: ", paste(missing_sheets, collapse = ", "))
  out <- list(
    endpoints = readxl::read_excel(locked_path, sheet = "Analysis_Endpoints", .name_repair = "minimal", guess_max = 100000),
    mapping = readxl::read_excel(locked_path, sheet = "Study_Mapping", .name_repair = "minimal", guess_max = 100000),
    study_covariates = readxl::read_excel(locked_path, sheet = "Study_Covariates", .name_repair = "minimal", guess_max = 100000),
    study_jbi = readxl::read_excel(locked_path, sheet = "Risk_of_Bias", .name_repair = "minimal", guess_max = 100000),
    database_hash = observed_hash,
    database_path = locked_path
  )
  publication_status <- readxl::read_excel(
    locked_path, sheet = "Publication_Status", .name_repair = "minimal", guess_max = 100000
  )
  required_status <- c("Publication_ID", "Publication_Status", "Peer_Reviewed_YN")
  missing_status <- setdiff(required_status, names(publication_status))
  if (length(missing_status)) stop("Publication status file is missing: ", paste(missing_status, collapse = ", "))
  if (anyDuplicated(publication_status$Publication_ID)) stop("Duplicate Publication_ID in Publication_Status")
  mapped_ids <- sort(unique(as.character(out$mapping$Publication_ID)))
  status_ids <- sort(unique(as.character(publication_status$Publication_ID)))
  if (!identical(mapped_ids, status_ids)) {
    stop("Publication_Status does not provide exact coverage of the 189 mapped publications")
  }
  mapping_for_status <- out$mapping |>
    tidyr::separate_rows(Canonical_Study_ID, sep = ";\\s*") |>
    dplyr::mutate(Canonical_Study_ID = trimws(Canonical_Study_ID))
  canonical_status <- mapping_for_status |>
    dplyr::select(Publication_ID, Canonical_Study_ID) |>
    dplyr::left_join(
      publication_status |>
        dplyr::select(Publication_ID, Publication_Status, Peer_Reviewed_YN),
      by = "Publication_ID"
    ) |>
    dplyr::group_by(Canonical_Study_ID) |>
    dplyr::summarise(
      Peer_Reviewed_Study_YN = ifelse(any(Peer_Reviewed_YN == "Yes"), "Yes", "No"),
      Publication_Statuses = paste(sort(unique(Publication_Status)), collapse = "; "),
      Publication_IDs = paste(sort(unique(Publication_ID)), collapse = "; "),
      .groups = "drop"
    )
  out$publication_status <- publication_status
  out$canonical_publication_status <- canonical_status
  missing_canonical_status <- setdiff(
    unique(as.character(out$endpoints$Canonical_Study_ID)),
    unique(as.character(canonical_status$Canonical_Study_ID))
  )
  if (length(missing_canonical_status)) {
    stop("Publication status could not be mapped to study records: ",
         paste(missing_canonical_status, collapse = ", "))
  }
  numeric_fields <- intersect(c("R", "I", "S", "N", "Resistance_Rate", "Year"), names(out$endpoints))
  out$endpoints <- out$endpoints |>
    dplyr::mutate(dplyr::across(dplyr::all_of(numeric_fields), ~ suppressWarnings(as.numeric(.x))))
  out$analysis_data <- out$endpoints |>
    dplyr::left_join(out$study_covariates, by = "Canonical_Study_ID", suffix = c("", "_study")) |>
    dplyr::left_join(canonical_status, by = "Canonical_Study_ID")
  append_analysis_log(
    "load_locked_data", "none", "all locked endpoint rows", nrow(out$endpoints), nrow(out$endpoints),
    dplyr::n_distinct(out$endpoints$Canonical_Study_ID), "read-only import", "PASS", NA_character_, locked_path
  )
  out
}
