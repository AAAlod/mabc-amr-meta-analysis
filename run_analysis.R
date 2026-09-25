project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
Sys.setenv(JGAR_PROJECT_ROOT = project_root)

scripts <- c(
  "00_setup.R", "01_load_locked_data.R", "02_data_validation.R",
  "03_primary_glmm.R", "03b_legacy_models.R", "03c_freeman_tukey_auxiliary.R",
  "04_SIR_analysis.R", "05_clarithromycin.R", "06_subspecies.R",
  "06b_macrolide_context.R", "07_meta_regression.R", "07b_geography.R",
  "08_sensitivity.R", "08b_drug_specific.R", "09_risk_of_bias.R",
  "10_tables.R", "11_figures.R", "12_final_QC.R"
)
for (script in scripts) source(file.path(project_root, "R", script), local = .GlobalEnv)

check_packages(unique(c(required_packages, "forcats")))
db <- load_locked_data()
validate_locked_data(db)
static_code_checks()

if (!as_flag(CONFIG$run_full_analysis)) {
  message("Schema, lock hash, and static code checks passed.")
  message("Full analysis was not run because config/run_full_analysis is FALSE.")
  stop("Full analysis is disabled by config/run_full_analysis=FALSE.", call. = FALSE)
}

analysis_data <- db$analysis_data

safe_result <- function(name, expr) {
  tryCatch(
    expr,
    error = function(e) {
      append_analysis_log(name, "see analysis specification", "not estimable", 0, 0, 0,
                          "not completed", "FAILED", conditionMessage(e))
      tibble::tibble(Analysis = name, Model = "not estimable", Warnings = conditionMessage(e))
    }
  )
}

primary_specs <- list(
  AMK = list(drug = "AMK", reading = NULL),
  CLR_D14 = list(drug = "CLR", reading = "Extended_D14"),
  FOX = list(drug = "FOX", reading = NULL),
  IPM = list(drug = "IPM", reading = NULL),
  LZD = list(drug = "LZD", reading = NULL)
)

primary_parts <- list()
legacy_parts <- list()
ft_parts <- list()
for (name in names(primary_specs)) {
  spec <- primary_specs[[name]]
  keep <- analysis_data$Drug == spec$drug & analysis_data$Analysis_Level == "overall"
  if (!is.null(spec$reading)) keep <- keep & analysis_data$CLR_Reading_Group == spec$reading
  d <- analysis_data[keep %in% TRUE, , drop = FALSE]
  primary_parts[[name]] <- safe_result(
    paste0("primary_", name),
    fit_binomial_multilevel_glmm(d, paste0("primary_", name), "resistant", "Primary all eligible")
  )
  legacy_parts[[name]] <- safe_result(
    paste0("legacy_", name),
    fit_legacy_logit_reml_cr2(d, paste0("legacy_", name))
  )
  ft_parts[[name]] <- safe_result(
    paste0("freeman_tukey_", name),
    fit_freeman_tukey_auxiliary(d, paste0("freeman_tukey_", name))
  )
}
primary <- dplyr::bind_rows(primary_parts, .id = "Analysis")
legacy <- dplyr::bind_rows(legacy_parts, .id = "Analysis")
freeman_tukey <- dplyr::bind_rows(ft_parts, .id = "Analysis")

sir <- run_sir_analysis(analysis_data)
clr <- run_clarithromycin_analysis(analysis_data)
subspecies <- safe_result("CLR_D14_massiliense_composition", run_subspecies_composition_analysis(analysis_data))
macrolide_context <- summarise_macrolide_context(analysis_data)
macrolide_feasibility <- dplyr::bind_rows(lapply(
  c("erm41_status", "erm41_T28_C28", "rrl_status", "rrl_mutation",
    "rrl_mutants_excluded_YN", "Prior_macrolide_exposure"),
  function(v) macrolide_moderator_feasibility(analysis_data, v)
))

sensitivities <- run_core_sensitivities(analysis_data)
rob <- summarise_risk_of_bias(db$study_jbi)
low_risk <- run_low_risk_key_outcomes(analysis_data)
coverage <- drug_evidence_coverage(analysis_data)
amk_breakpoints <- amikacin_breakpoint_audit(analysis_data)
amk_breakpoint_models <- run_amk_breakpoint_strata(analysis_data)
tgc_breakpoints <- tigecycline_breakpoint_coverage(analysis_data)

temporal_midpoint <- list()
for (name in names(primary_specs)) {
  spec <- primary_specs[[name]]
  temporal_midpoint[[name]] <- safe_result(
    paste0("temporal_midpoint_", name),
    run_temporal_meta_regression(analysis_data, spec$drug, spec$reading)
  )
}
temporal_midpoint <- dplyr::bind_rows(temporal_midpoint, .id = "Analysis")

geography <- geographic_evidence_coverage(analysis_data, drugs = unique(unlist(lapply(primary_specs, `[[`, "drug"))))
country_pooling <- run_geographic_pooling(
  analysis_data |> dplyr::filter(Drug %in% unique(unlist(lapply(primary_specs, `[[`, "drug"))), Analysis_Level == "overall"),
  "Country", min_studies = 3L, min_N = 100L
)

subspecies_primary <- if (is.list(subspecies) && !is.data.frame(subspecies)) subspecies$primary else subspecies
subspecies_eligibility <- if (is.list(subspecies) && !is.data.frame(subspecies)) subspecies$eligibility else tibble::tibble()

results <- list(
  Primary = standardize_result_table(primary),
  Legacy_REML_CR2 = standardize_result_table(legacy),
  Freeman_Tukey_Auxiliary = standardize_result_table(freeman_tukey),
  SIR = standardize_result_table(sir$results),
  SIR_Coverage = sir$coverage,
  CLR_Read_Day_Coverage = clr$coverage,
  CLR_Pooled = standardize_result_table(clr$pooled),
  CLR_Paired_Cohorts = clr$pairs,
  CLR_Paired_Summary = clr$pair_summary,
  CLR_Paired_D3_72h = clr$pairs_d3_72h,
  CLR_Paired_D3_72h_Summary = clr$pair_summary_d3_72h,
  Subspecies_Composition = subspecies_primary,
  Subspecies_Eligibility = subspecies_eligibility,
  Macrolide_Context = macrolide_context,
  Macrolide_Moderator_Feasibility = macrolide_feasibility,
  Sensitivities = standardize_result_table(sensitivities),
  RoB_Overall = rob$overall,
  RoB_Items = rob$items,
  Low_Risk = low_risk,
  Drug_Evidence_Coverage = coverage,
  AMK_Breakpoint_Audit = amk_breakpoints,
  AMK_Breakpoint_Models = amk_breakpoint_models,
  TGC_Breakpoint_Coverage = tgc_breakpoints,
  Temporal_Sampling_Midpoint = temporal_midpoint,
  Country_Evidence_Coverage = geography,
  Country_Pooled_Evidence = country_pooling
)

write_analysis_outputs(results)

# Figures use the same endpoints and estimates as the tabular outputs.
if (nrow(primary) && "Pooled_estimate" %in% names(primary)) {
  save_publication_figure(plot_primary_pooled_resistance(primary), "Figure_primary_pooled_resistance", 180, 125)
}
if (nrow(sir$results) && "Pooled_estimate" %in% names(sir$results)) {
  save_publication_figure(plot_sir_distribution(sir$results), "Figure_SIR_distribution", 180, 105)
}
if (nrow(clr$pairs)) {
  save_publication_figure(plot_clarithromycin_paired(clr$pairs), "Figure_CLR_early_D14_paired_cohorts", 120, 110)
}
save_publication_figure(plot_amikacin_forest(analysis_data), "Figure_AMK_forest", 180, 220)
save_publication_figure(plot_clarithromycin_forest(analysis_data), "Figure_CLR_D14_forest", 180, 220)
save_publication_figure(plot_subspecies_forest(analysis_data), "Figure_CLR_subspecies_forest", 180, 220)
if (nrow(sensitivities) && "Pooled_estimate" %in% names(sensitivities)) {
  save_publication_figure(plot_methodological_sensitivity(sensitivities), "Figure_methodological_sensitivity", 180, 160)
}
save_publication_figure(plot_risk_of_bias_summary(rob$items), "Figure_RoB_summary", 160, 100)
save_publication_figure(plot_risk_of_bias_traffic_light(db$study_jbi), "Figure_RoB_traffic_light", 180, 240)

final_output_qc(results)
message("Full analysis completed. Review warnings and logs before using any number in the manuscript.")
