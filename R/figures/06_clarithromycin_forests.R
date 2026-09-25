plot_clarithromycin_forest <- function(data, reading_group = "Extended_D14", analysis_level = "overall") {
  d <- data |>
    dplyr::filter(Drug == "CLR", CLR_Reading_Group == reading_group, Analysis_Level == analysis_level)
  plot_endpoint_forest(d, paste0("Clarithromycin resistance: ", reading_group, ", ", analysis_level))
}

