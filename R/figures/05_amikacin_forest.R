plot_amikacin_forest <- function(data) {
  d <- data |>
    dplyr::filter(Drug == "AMK", Analysis_Level == "overall")
  plot_endpoint_forest(d, "Amikacin resistance in overall MABC isolates")
}

