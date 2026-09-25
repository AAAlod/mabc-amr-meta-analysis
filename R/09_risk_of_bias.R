summarise_risk_of_bias <- function(study_jbi) {
  overall <- study_jbi |>
    dplyr::count(Project_Risk, name = "n_studies") |>
    dplyr::mutate(proportion = n_studies / sum(n_studies), summary_type = "overall")
  item_cols <- intersect(paste0("Q", 1:9), names(study_jbi))
  items <- study_jbi |>
    dplyr::select(Canonical_Study_ID, dplyr::all_of(item_cols)) |>
    tidyr::pivot_longer(dplyr::all_of(item_cols), names_to = "item", values_to = "judgement") |>
    dplyr::count(item, judgement, name = "n_studies") |>
    dplyr::group_by(item) |>
    dplyr::mutate(proportion = n_studies / sum(n_studies), summary_type = "item") |>
    dplyr::ungroup()
  list(overall = overall, items = items)
}

run_low_risk_key_outcomes <- function(data) {
  specifications <- list(
    AMK_overall = list(drug = "AMK", level = "overall", reading = NULL),
    CLR_D14_overall = list(drug = "CLR", level = "overall", reading = "Extended_D14"),
    CLR_D14_abscessus = list(drug = "CLR", level = "abscessus", reading = "Extended_D14"),
    CLR_D14_massiliense = list(drug = "CLR", level = "massiliense", reading = "Extended_D14")
  )
  out <- list()
  for (name in names(specifications)) {
    spec <- specifications[[name]]
    keep <- data$Drug == spec$drug & data$Analysis_Level == spec$level & tolower(data$Risk_of_Bias) == "low"
    if (!is.null(spec$reading)) keep <- keep & data$CLR_Reading_Group == spec$reading
    d <- data[keep %in% TRUE, , drop = FALSE]
    out[[name]] <- tryCatch(
      fit_binomial_multilevel_glmm(d, paste0("low_risk_", name), "resistant", "Low risk of bias only"),
      error = function(e) tibble::tibble(Analysis = name, Model = "not estimable", Warnings = conditionMessage(e))
    )
  }
  dplyr::bind_rows(out, .id = "Analysis")
}
