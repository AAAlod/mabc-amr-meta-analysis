static_code_checks <- function() {
  files <- list.files(file.path(PROJECT_ROOT, "R"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
  files <- files[!grepl("12_final_QC\\.R$", files)]
  lines <- unlist(lapply(files, readLines, warn = FALSE, encoding = "UTF-8"), use.names = FALSE)
  failures <- list(
    old_endpoint_constant = grep("\\b2602\\b", lines, value = TRUE),
    formal_small_study_tests = grep("regtest\\(|ranktest\\(|trimfill\\(", lines, value = TRUE, ignore.case = TRUE),
    one_minus_r_as_susceptible = grep("1\\s*-\\s*R.*suscept", lines, value = TRUE, ignore.case = TRUE),
    unsupported_prespecified = grep("prespecified", lines, value = TRUE, ignore.case = TRUE),
    silent_glmm_continuity_correction = grep("glmer.*(add\\s*=|0\\.5)", lines, value = TRUE, ignore.case = TRUE)
  )
  report <- tibble::tibble(
    check = names(failures),
    status = vapply(failures, function(x) if (length(x)) "FAIL" else "PASS", character(1)),
    matches = vapply(failures, function(x) paste(x, collapse = " | "), character(1))
  )
  utils::write.csv(report, file.path(PROJECT_ROOT, "output", "static_code_checks.csv"), row.names = FALSE)
  if (any(report$status == "FAIL")) stop("Static code check failed; see output/static_code_checks.csv")
  report
}

final_output_qc <- function(results = NULL) {
  static <- static_code_checks()
  if (!is.null(results)) {
    tables <- Filter(is.data.frame, results)
    for (nm in names(tables)) {
      x <- tables[[nm]]
      if (all(c("Pooled_estimate", "CI_lower", "CI_upper") %in% names(x))) {
        bad <- x |>
          dplyr::filter(!is.na(Pooled_estimate),
                        Pooled_estimate < 0 | Pooled_estimate > 1 |
                          CI_lower < 0 | CI_upper > 1 | CI_lower > Pooled_estimate | CI_upper < Pooled_estimate)
        if (nrow(bad)) stop("Invalid pooled interval in result table: ", nm)
      }
    }
  }
  failed <- ANALYSIS_LOG |>
    dplyr::filter(toupper(dplyr::coalesce(convergence, "")) == "FAILED")
  utils::write.csv(
    failed,
    file.path(PROJECT_ROOT, "output", "analysis_failures.csv"),
    row.names = FALSE,
    na = ""
  )
  if (nrow(failed)) {
    stop(
      "Final QC failed: ", nrow(failed),
      " analysis task(s) remain FAILED. See output/analysis_failures.csv."
    )
  }
  write_session_info()
  static
}
