count_distinct_countries <- function(country) {
  values <- unique(stats::na.omit(as.character(country)))
  values <- setdiff(values, "Czech Republic and Slovakia")
  if ("Czech Republic and Slovakia" %in% country) {
    values <- union(values, c("Czech Republic", "Slovakia"))
  }
  length(values)
}

single_country_data <- function(data) {
  # The combined Czech/Slovak report has no country-specific denominator.
  data |> dplyr::filter(!is.na(Country), Country != "Czech Republic and Slovakia")
}

geographic_evidence_coverage <- function(data, drugs = NULL) {
  d <- single_country_data(data)
  if (!is.null(drugs)) d <- d |> dplyr::filter(Drug %in% drugs)
  d |>
    dplyr::group_by(Drug, Country) |>
    dplyr::summarise(
      endpoints = dplyr::n(), studies = dplyr::n_distinct(Canonical_Study_ID),
      cohorts = dplyr::n_distinct(Cohort_ID), clusters = dplyr::n_distinct(Related_Report_Cluster_ID),
      R = sum(R, na.rm = TRUE), N = sum(N, na.rm = TRUE), .groups = "drop"
    ) |>
    dplyr::mutate(evidence_scope = "published evidence; not national surveillance")
}

run_geographic_pooling <- function(data, level = "Country", min_studies = 3L, min_N = 100L) {
  stopifnot(identical(level, "Country"))
  data <- single_country_data(data)
  groups <- split(data, interaction(data$Drug, data$Country, drop = TRUE, lex.order = TRUE))
  out <- list()
  for (name in names(groups)) {
    d <- groups[[name]]
    if (dplyr::n_distinct(d$Canonical_Study_ID) < min_studies || sum(d$N, na.rm = TRUE) < min_N) next
    out[[name]] <- tryCatch(
      fit_binomial_multilevel_glmm(
        d, paste0("geography_Country_", name), "resistant",
        paste0("Country evidence synthesis; k>=", min_studies, "; N>=", min_N)
      ) |>
        dplyr::mutate(Geographic_level = "Country", Geographic_unit = unique(d$Country)[1]),
      error = function(e) tibble::tibble(
        Drug = unique(d$Drug)[1], Geographic_level = "Country", Geographic_unit = unique(d$Country)[1],
        Model = "not estimable", Warnings = conditionMessage(e)
      )
    )
  }
  dplyr::bind_rows(out)
}
