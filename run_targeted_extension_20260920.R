project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
Sys.setenv(JGAR_PROJECT_ROOT = project_root)

scripts <- c(
  "00_setup.R", "01_load_locked_data.R", "02_data_validation.R",
  "03_primary_glmm.R", "06_subspecies.R", "07_meta_regression.R",
  "07b_geography.R", "08_sensitivity.R", "09_risk_of_bias.R"
)
for (script in scripts) source(file.path(project_root, "R", script), local = FALSE)

check_packages(unique(c(required_packages, "openxlsx")))
db <- load_locked_data()
validate_locked_data(db)
analysis_data <- db$analysis_data

out_dir <- file.path(project_root, "output", "targeted_extension_20260920")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

not_estimable <- function(name, drug, data, reason, sensitivity_label = NA_character_) {
  tibble::tibble(
    Analysis = name,
    Drug = drug,
    Outcome = "resistant",
    Analysis_level = paste(unique(stats::na.omit(data$Analysis_Level)), collapse = ";"),
    Reading_time = paste(unique(stats::na.omit(data$CLR_Reading_Group)), collapse = ";"),
    k_endpoints = nrow(data),
    n_independent_studies = dplyr::n_distinct(data$Canonical_Study_ID),
    n_cohorts = dplyr::n_distinct(data$Cohort_ID),
    n_related_report_clusters = dplyr::n_distinct(data$Related_Report_Cluster_ID),
    n_countries = count_distinct_countries(data$Country),
    R_or_events = sum(data$R, na.rm = TRUE),
    N_tested = sum(data$N, na.rm = TRUE),
    Pooled_estimate = NA_real_, CI_lower = NA_real_, CI_upper = NA_real_,
    PI_lower = NA_real_, PI_upper = NA_real_,
    Tau2_related_report = NA_real_, Tau2_cohort = NA_real_, Tau2_total = NA_real_,
    Q = NA_real_, Q_df = NA_real_, Q_p = NA_real_, Approx_I2 = NA_real_,
    Model = "not estimable", Sensitivity_label = sensitivity_label,
    Convergence = "NOT ESTIMABLE", Singular_fit = NA, Boundary_flag = NA,
    Warnings = reason, Database_SHA256 = CONFIG$locked_xlsx_sha256
  )
}

safe_fit <- function(data, name, drug, sensitivity_label) {
  tryCatch(
    fit_binomial_multilevel_glmm(
      data, analysis_name = name, outcome = "resistant",
      sensitivity_label = sensitivity_label
    ) |>
      dplyr::mutate(Analysis = name, .before = 1),
    error = function(e) not_estimable(name, drug, data, conditionMessage(e), sensitivity_label)
  )
}

# Secondary drug outcomes use the primary GLMM and endpoint hierarchy.
secondary_drugs <- c("CIP", "MFX", "DOX", "MIN", "SXT")
secondary_results <- lapply(secondary_drugs, function(drug) {
  d <- analysis_data |>
    dplyr::filter(Drug == drug, Analysis_Level == "overall")
  safe_fit(d, paste0("secondary_", drug, "_overall"), drug,
           "All eligible overall-MABC endpoints")
}) |>
  dplyr::bind_rows()

# CLR day-14 subspecies estimates and identification-quality restriction.
clr_levels <- c("abscessus", "massiliense", "bolletii")

`%+%` <- function(a, b) paste0(a, b)

clr_subspecies_results <- list()
clr_subspecies_id_results <- list()
clr_id_eligibility <- list()
for (level in clr_levels) {
  d <- analysis_data |>
    dplyr::filter(
      Drug == "CLR", Analysis_Level == level,
      CLR_Reading_Group == "Extended_D14"
    )
  clr_subspecies_results[[level]] <- safe_fit(
    d, paste0("CLR_D14_", level), "CLR", "CLR D14 by subspecies"
  )

  method <- if ("Subspecies_identification_method" %in% names(d)) {
    d$Subspecies_identification_method
  } else {
    rep(NA_character_, nrow(d))
  }
  keep <- strict_reliable_subspecies_id(method)
  d_reliable <- d[keep %in% TRUE, , drop = FALSE]
  clr_id_eligibility[[level]] <- tibble::tibble(
    Analysis_level = level,
    all_endpoints = nrow(d),
    all_studies = dplyr::n_distinct(d$Canonical_Study_ID),
    all_N = sum(d$N, na.rm = TRUE),
    reliable_ID_endpoints = nrow(d_reliable),
    reliable_ID_studies = dplyr::n_distinct(d_reliable$Canonical_Study_ID),
    reliable_ID_N = sum(d_reliable$N, na.rm = TRUE)
  )
  clr_subspecies_id_results[[level]] <- safe_fit(
    d_reliable, paste0("CLR_D14_", level, "_reliable_ID"), "CLR",
    "Reliable subspecies-identification methods only"
  )
}
clr_subspecies_results <- dplyr::bind_rows(clr_subspecies_results)
clr_subspecies_id_results <- dplyr::bind_rows(clr_subspecies_id_results)
clr_id_eligibility <- dplyr::bind_rows(clr_id_eligibility)

# AMK broth-microdilution restriction.
amk_all <- analysis_data |>
  dplyr::filter(Drug == "AMK", Analysis_Level == "overall")
amk_bmd_mask <- is_bmd(paste(amk_all$AST_Method_Locked, amk_all$AST_Method))
amk_bmd <- amk_all[amk_bmd_mask %in% TRUE, , drop = FALSE]
amk_bmd_result <- safe_fit(
  amk_bmd, "AMK_BMD_only", "AMK", "Broth microdilution only"
)

# AMK low-risk restriction; an inestimable model remains visible in the output.
amk_low <- amk_all[tolower(amk_all$Risk_of_Bias) == "low", , drop = FALSE]
amk_low_result <- safe_fit(
  amk_low, "AMK_low_risk_only", "AMK", "Review-defined low risk of bias only"
)

# Country estimates describe published evidence.
geography_drugs <- c("AMK", "CLR", "FOX", "IPM", "LZD", secondary_drugs,
                     "TGC", "TOB", "AMC")
geo_data <- analysis_data |>
  dplyr::filter(
    Drug %in% geography_drugs,
    Analysis_Level == "overall",
    Drug != "CLR" | CLR_Reading_Group == "Extended_D14"
  )
country_coverage <- geographic_evidence_coverage(geo_data, drugs = geography_drugs)
country_pooled <- run_geographic_pooling(geo_data, level = "Country", min_studies = 3L, min_N = 100L)

# Retain separate CSV results alongside the extension workbook.
outputs <- list(
  Secondary_Drug_GLMM = secondary_results,
  CLR_Subspecies_GLMM = clr_subspecies_results,
  CLR_Subspecies_ID_Sensitivity = clr_subspecies_id_results,
  CLR_ID_Eligibility = clr_id_eligibility,
  AMK_BMD_Only = amk_bmd_result,
  AMK_Low_Risk_Only = amk_low_result,
  Country_Evidence_Coverage = country_coverage,
  Country_Pooled_Evidence = country_pooled
)

for (nm in names(outputs)) {
  utils::write.csv(outputs[[nm]], file.path(out_dir, paste0(nm, ".csv")),
                   row.names = FALSE, na = "")
}
openxlsx::write.xlsx(
  outputs,
  file.path(out_dir, "JGAR_Targeted_Analysis_Extension_20260920.xlsx"),
  overwrite = TRUE
)

utils::write.csv(ANALYSIS_LOG, file.path(out_dir, "targeted_analysis_log.csv"),
                 row.names = FALSE, na = "")
sink(file.path(out_dir, "sessionInfo.txt"))
print(sessionInfo())
sink()

summary_lines <- c(
  "# Targeted analysis extension",
  "",
  paste0("- Peer-review input SHA-256: `", CONFIG$locked_xlsx_sha256, "`"),
  "- The peer-review input was read and hash-validated.",
  "- Secondary drugs: CIP, MFX, DOX, MIN and SXT.",
  "- CLR D14: abscessus, massiliense and bolletii, plus identification-quality restrictions.",
  "- AMK: BMD-only and review-defined low-risk-only restrictions.",
  "- Geography: single-country published evidence; the combined Czech/Slovak record is unallocated.",
  "",
  paste0("- Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"))
)
writeLines(summary_lines, file.path(out_dir, "README.md"), useBytes = TRUE)

message("Targeted extension complete: ", out_dir)
