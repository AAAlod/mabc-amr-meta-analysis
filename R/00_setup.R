options(stringsAsFactors = FALSE, warn = 1)

PROJECT_ROOT <- normalizePath(
  Sys.getenv("JGAR_PROJECT_ROOT", unset = getwd()),
  winslash = "/", mustWork = TRUE
)

# A project-local library may be used to reproduce the package versions. It is never
# populated or updated silently by the analysis scripts.
PROJECT_LIBRARY <- file.path(PROJECT_ROOT, "R-library")
if (dir.exists(PROJECT_LIBRARY)) .libPaths(c(PROJECT_LIBRARY, .libPaths()))

required_packages <- c(
  "readxl", "openxlsx", "dplyr", "tidyr", "purrr", "stringr", "tibble",
  "lme4", "metafor", "clubSandwich", "meta", "ggplot2", "scales",
  "patchwork", "digest", "jsonlite"
)

check_packages <- function(packages = required_packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Missing required R packages: ", paste(missing, collapse = ", "),
      "\nInstall them explicitly before the formal run. The analysis code does not silently install or update packages."
    )
  }
  invisible(TRUE)
}

read_config <- function(path = file.path(PROJECT_ROOT, "config", "analysis_config.csv")) {
  cfg <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(c("key", "value") %in% names(cfg))) stop("Invalid analysis_config.csv")
  stats::setNames(as.list(cfg$value), cfg$key)
}

CONFIG <- read_config()
set.seed(as.integer(CONFIG$random_seed))

dir.create(file.path(PROJECT_ROOT, "output"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(PROJECT_ROOT, "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(PROJECT_ROOT, "figures"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(PROJECT_ROOT, "logs"), showWarnings = FALSE, recursive = TRUE)

ANALYSIS_LOG <- tibble::tibble(
  analysis_name = character(), database_hash = character(), timestamp = character(),
  filters = character(), endpoint_definition = character(), rows_before = integer(),
  rows_after = integer(), studies_included = integer(), model = character(),
  convergence = character(), warnings = character(), output_file = character()
)

append_analysis_log <- function(analysis_name, filters, endpoint_definition,
                                rows_before, rows_after, studies_included,
                                model = NA_character_, convergence = NA_character_,
                                warnings = NA_character_, output_file = NA_character_) {
  entry <- tibble::tibble(
    analysis_name = analysis_name,
    database_hash = CONFIG$locked_xlsx_sha256,
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    filters = filters,
    endpoint_definition = endpoint_definition,
    rows_before = as.integer(rows_before), rows_after = as.integer(rows_after),
    studies_included = as.integer(studies_included), model = model,
    convergence = convergence, warnings = warnings, output_file = output_file
  )
  ANALYSIS_LOG <<- dplyr::bind_rows(ANALYSIS_LOG, entry)
  utils::write.csv(ANALYSIS_LOG, file.path(PROJECT_ROOT, "logs", "analysis_log.csv"), row.names = FALSE, na = "")
  invisible(entry)
}

filter_with_log <- function(data, keep, analysis_name, filter_description, endpoint_definition) {
  before <- nrow(data)
  keep[is.na(keep)] <- FALSE
  out <- data[keep, , drop = FALSE]
  append_analysis_log(
    analysis_name, filter_description, endpoint_definition, before, nrow(out),
    dplyr::n_distinct(out$Canonical_Study_ID), model = "filter only",
    convergence = "not applicable"
  )
  out
}

write_session_info <- function() {
  sink(file.path(PROJECT_ROOT, "output", "sessionInfo.txt"))
  on.exit(sink(), add = TRUE)
  print(sessionInfo())
}

as_flag <- function(x) tolower(trimws(as.character(x))) %in% c("true", "yes", "1")

