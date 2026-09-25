Sys.setenv(JGAR_PROJECT_ROOT = normalizePath(".", winslash = "/", mustWork = TRUE))
source("R/00_setup.R")
source("R/01_load_locked_data.R")
source("R/02_data_validation.R")
source("R/03_primary_glmm.R")
source("R/07b_geography.R")

db <- load_locked_data()
validate_locked_data(db)
d <- db$analysis_data
d <- d[d$Drug == "AMK" & d$Analysis_Level == "overall", , drop = FALSE]

cat(
  "SMOKE INPUT endpoints=", nrow(d),
  " studies=", dplyr::n_distinct(d$Canonical_Study_ID),
  " cohorts=", dplyr::n_distinct(d$Cohort_ID),
  " clusters=", dplyr::n_distinct(d$Related_Report_Cluster_ID), "\n",
  sep = ""
)

result <- fit_binomial_multilevel_glmm(
  d,
  "preflight_AMK_full_GLMM",
  "resistant",
  "runtime smoke test only"
)
print(result[, c(
  "Drug", "k_endpoints", "n_independent_studies", "n_cohorts",
  "n_related_report_clusters", "Model", "Convergence", "Singular_fit",
  "Boundary_flag", "Warnings"
)])
utils::write.csv(
  result,
  file.path(PROJECT_ROOT, "output", "preflight_runtime_smoke.csv"),
  row.names = FALSE,
  na = ""
)
sink(file.path(PROJECT_ROOT, "output", "preflight_sessionInfo.txt"))
print(sessionInfo())
sink()
cat("USED_FALLBACK=", attr(result, "used_fallback"), "\n", sep = "")
if (isTRUE(attr(result, "used_fallback"))) quit(save = "no", status = 3L)
cat("FULL GLMM SMOKE TEST PASS\n")
