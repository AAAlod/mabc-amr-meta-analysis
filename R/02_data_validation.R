validate_locked_data <- function(db) {
  x <- db$endpoints
  required <- c(
    "Endpoint_ID", "Canonical_Study_ID", "Cohort_ID", "Related_Report_Cluster_ID",
    "Primary_Unit_Key", "Drug", "Analysis_Level", "Read_Day",
    "CLR_Read_Day_Normalized", "CLR_Reading_Group", "R", "N",
    "Endpoint_Identity_Changed", "Lock_Version"
  )
  missing_columns <- setdiff(required, names(x))
  if (length(missing_columns)) stop("Locked endpoint table is missing: ", paste(missing_columns, collapse = ", "))

  checks <- tibble::tribble(
    ~check, ~observed, ~expected,
    "endpoint_rows", nrow(x), as.integer(CONFIG$expected_endpoints),
    "unique_endpoint_id", dplyr::n_distinct(x$Endpoint_ID), as.integer(CONFIG$expected_endpoints),
    "unique_primary_unit_key", dplyr::n_distinct(x$Primary_Unit_Key), as.integer(CONFIG$expected_endpoints),
    "publications", nrow(db$mapping), as.integer(CONFIG$expected_publications),
    "study_records", dplyr::n_distinct(x$Canonical_Study_ID), as.integer(CONFIG$expected_study_records),
    "cohorts", dplyr::n_distinct(x$Cohort_ID), as.integer(CONFIG$expected_cohorts),
    "related_report_clusters", dplyr::n_distinct(x$Related_Report_Cluster_ID), as.integer(CONFIG$expected_related_report_clusters)
  ) |>
    dplyr::mutate(status = dplyr::if_else(observed == expected, "PASS", "FAIL"))

  invalid_rn <- x |>
    dplyr::filter(is.na(R) | is.na(N) | N <= 0 | R < 0 | R > N)
  invalid_sir <- x |>
    dplyr::filter(!is.na(S), !is.na(I), !is.na(R), !is.na(N), abs(S + I + R - N) > 1e-8)
  identity_changes <- x |>
    dplyr::filter(is.na(Endpoint_Identity_Changed) | Endpoint_Identity_Changed != "No")

  # A single-day CLR endpoint must enter the corresponding reading-time group.
  clr_single_day <- x |>
    dplyr::filter(Drug == "CLR", as.character(Read_Day) %in% c("3", "4", "5", "14")) |>
    dplyr::mutate(
      expected_group = dplyr::case_when(
        as.character(Read_Day) == "3" ~ "Early_D3",
        as.character(Read_Day) %in% c("4", "5") ~ "Early_D4_D5",
        TRUE ~ "Extended_D14"
      ),
      expected_normalized = paste0("d", as.character(Read_Day))
    )
  clr_time_mismatch <- clr_single_day |>
    dplyr::filter(is.na(CLR_Reading_Group) | is.na(CLR_Read_Day_Normalized) |
                  CLR_Reading_Group != expected_group |
                  CLR_Read_Day_Normalized != expected_normalized)

  if (any(checks$status == "FAIL")) stop("Locked database count/identity validation failed")
  if (nrow(invalid_rn)) stop("Invalid R/N rows: ", paste(invalid_rn$Endpoint_ID, collapse = ", "))
  if (nrow(invalid_sir)) stop("Invalid complete S/I/R/N rows: ", paste(invalid_sir$Endpoint_ID, collapse = ", "))
  if (nrow(identity_changes)) stop("Endpoint identity changed for one or more rows")
  if (nrow(clr_time_mismatch)) {
    stop("CLR reading-time mapping mismatch: ",
         paste(clr_time_mismatch$Endpoint_ID, collapse = ", "))
  }
  if (nrow(db$publication_status) != as.integer(CONFIG$expected_publications)) {
    stop("Publication status coverage is incomplete")
  }
  if (any(!db$publication_status$Publication_Status %in%
          c("Peer-reviewed journal article", "Preprint", "Thesis/dissertation", "Conference/non-peer-reviewed"))) {
    stop("Unexpected Publication_Status value")
  }

  utils::write.csv(checks, file.path(PROJECT_ROOT, "output", "locked_data_validation.csv"), row.names = FALSE)
  append_analysis_log(
    "validate_locked_data", "identity, R/N, S/I/R/N and count checks", "all locked endpoint rows",
    nrow(x), nrow(x), dplyr::n_distinct(x$Canonical_Study_ID), "validation", "PASS", NA_character_,
    file.path(PROJECT_ROOT, "output", "locked_data_validation.csv")
  )
  invisible(checks)
}
