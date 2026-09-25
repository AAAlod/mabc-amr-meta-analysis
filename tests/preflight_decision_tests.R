Sys.setenv(JGAR_PROJECT_ROOT = normalizePath(".", winslash = "/", mustWork = TRUE))
source("R/00_setup.R")
source("R/01_load_locked_data.R")
source("R/02_data_validation.R")
source("R/03_primary_glmm.R")
source("R/04_SIR_analysis.R")
source("R/05_clarithromycin.R")
source("R/06_subspecies.R")
source("R/07b_geography.R")
source("R/08_sensitivity.R")
source("R/08b_drug_specific.R")
source("R/10_tables.R")
source("R/12_final_QC.R")

db <- load_locked_data()
validate_locked_data(db)
checks <- list()
add_check <- function(name, pass, detail) {
  checks[[name]] <<- data.frame(check = name, status = ifelse(isTRUE(pass), "PASS", "FAIL"), detail = detail)
  if (!isTRUE(pass)) stop("Preflight decision test failed: ", name, " — ", detail)
}

add_check("full_analysis_enabled", as_flag(CONFIG$run_full_analysis), paste("run_full_analysis=", CONFIG$run_full_analysis))
add_check("endpoint_count_2603", nrow(db$endpoints) == 2603L, paste("observed", nrow(db$endpoints)))
add_check("publication_status_coverage", nrow(db$publication_status) == 189L,
          paste("observed", nrow(db$publication_status)))
add_check(
  "publication_status_study_record_coverage",
  all(db$endpoints$Canonical_Study_ID %in% db$canonical_publication_status$Canonical_Study_ID),
  paste("covered study records", dplyr::n_distinct(db$canonical_publication_status$Canonical_Study_ID))
)
status_counts <- table(db$publication_status$Publication_Status)
add_check(
  "publication_status_distribution",
  identical(as.integer(status_counts[c("Peer-reviewed journal article", "Preprint", "Thesis/dissertation")]), c(180L, 3L, 6L)),
  paste(names(status_counts), as.integer(status_counts), collapse = "; ")
)
add_check("minimum_studies_for_pooling", as.integer(CONFIG$minimum_independent_studies_for_pooling) == 5L,
          CONFIG$minimum_independent_studies_for_pooling)
add_check("clr_primary_early_D3_D5", CONFIG$clarithromycin_primary_early == "D3-D5",
          CONFIG$clarithromycin_primary_early)
add_check("recent_CLSI_definition", CONFIG$recent_clsi_versions == "M24_3rd_ed_2018_or_later",
          CONFIG$recent_clsi_versions)
add_check("primary_temporal_variable", CONFIG$primary_temporal_variable == "sampling_midpoint",
          CONFIG$primary_temporal_variable)
add_check(
  "recent_CLSI_classifier",
  identical(
    is_recent_clsi(c("CLSI M24", "CLSI M24-A2", "CLSI M62"), c("3rd edition 2018", "2011", "2023")),
    c(TRUE, FALSE, TRUE)
  ),
  "2018 M24 and M62 are recent; M24-A2 2011 is older"
)

id_labels <- c(
  "rpoB sequencing", "erm(41) sequencing", "hsp65 sequencing",
  "rpoB and hsp65 sequencing", "multilocus sequencing; MALDI-TOF",
  "whole-genome sequencing", "validated subspecies-specific PCR"
)
add_check(
  "subspecies_identification_rule",
  identical(strict_reliable_subspecies_id(id_labels),
            c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE)),
  "single-marker rpoB, erm(41), and hsp65 are excluded; specified combinations are retained"
)

amk_classes <- db$analysis_data |>
  dplyr::filter(Drug == "AMK", Analysis_Level == "overall") |>
  dplyr::mutate(breakpoint_class = classify_amk_breakpoint(Breakpoint_Context_Locked)) |>
  dplyr::count(breakpoint_class)
add_check(
  "amk_breakpoint_coverage",
  identical(as.integer(amk_classes$n[match(c("CLSI parenteral", "Unclear/other"),
                                           amk_classes$breakpoint_class)]), c(9L, 121L)),
  "nine explicit parenteral endpoints; 121 endpoints with insufficiently specific criteria"
)
amk_models <- run_amk_breakpoint_strata(db$analysis_data)
unclear <- amk_models[amk_models$Sensitivity_label == "Unclear/other", , drop = FALSE]
add_check(
  "amk_unclear_descriptive_only",
  nrow(unclear) == 1L && identical(unclear$Model, "descriptive only") &&
    is.na(unclear$Pooled_estimate) && is.na(unclear$CI_lower) &&
    is.na(unclear$CI_upper),
  "uncomparable breakpoint endpoints are counted but never pooled"
)

quarantine <- db$endpoints[db$endpoints$Endpoint_ID %in% c("META-0675", "META-2520"), ]
add_check("quarantine_RN_retained", nrow(quarantine) == 2L && all(!is.na(quarantine$R)) && all(!is.na(quarantine$N)),
          paste(quarantine$Endpoint_ID, quarantine$R, quarantine$N, sep = ":", collapse = "; "))
add_check("quarantine_SI_missing", all(is.na(quarantine$S)) && all(is.na(quarantine$I)),
          "S and I remain missing and were not reconstructed")
ipm_complete <- complete_sir_data(db$analysis_data, "IPM")
add_check("META_0675_excluded_complete_SIR", !"META-0675" %in% ipm_complete$Endpoint_ID,
          "Resistance R/N remains available outside complete S/I/R analysis")

clr_coverage <- clarithromycin_read_day_coverage(db$analysis_data)
add_check(
  "CLR_exact_day_categories",
  all(c("D3", "72 h", "D4", "D5", "D7", "D14", "D21", "Unspecified") %in% as.character(clr_coverage$exact_read_day)),
  paste(as.character(clr_coverage$exact_read_day), collapse = ", ")
)

code_lines <- unlist(lapply(
  c(list.files("R", pattern = "[.]R$", recursive = TRUE, full.names = TRUE), "run_analysis.R"),
  readLines, warn = FALSE, encoding = "UTF-8"
), use.names = FALSE)
add_check(
  "no_legacy_CLR_OR",
  !any(grepl("metabin\\(|measure\\s*=\\s*['\"]OR|marginal.*odds ratio|paired.*odds ratio",
             code_lines, ignore.case = TRUE)),
  "No inferential CLR marginal/paired OR implementation found"
)
runner_lines <- readLines("run_analysis.R", warn = FALSE, encoding = "UTF-8")
add_check(
  "TGC_AMC_TOB_not_unqualified_primary",
  !any(grepl("^\\s*(TGC|AMC|TOB)\\s*=\\s*list", runner_lines)),
  "TGC/AMC/TOB are absent from the unconditional primary_specs list"
)

static_code_checks()
report <- dplyr::bind_rows(checks)
utils::write.csv(report, file.path(PROJECT_ROOT, "output", "preflight_decision_tests.csv"), row.names = FALSE, na = "")
cat("ALL PREFLIGHT DECISION TESTS PASS\n")
