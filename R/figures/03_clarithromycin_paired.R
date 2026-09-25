plot_clarithromycin_paired <- function(pairs) {
  long <- pairs |>
    dplyr::select(Cohort_ID, proportion_Early, proportion_D14) |>
    tidyr::pivot_longer(c(proportion_Early, proportion_D14), names_to = "reading", values_to = "proportion") |>
    dplyr::mutate(reading = factor(reading, levels = c("proportion_Early", "proportion_D14"), labels = c("Early", "D14")))
  ggplot2::ggplot(long, ggplot2::aes(x = reading, y = proportion, group = Cohort_ID)) +
    ggplot2::geom_line(color = "#999999", linewidth = 0.45, alpha = 0.75) +
    ggplot2::geom_point(ggplot2::aes(shape = reading), size = 2.2, color = "#0072B2") +
    ggplot2::scale_y_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(x = "Clarithromycin reading time", y = "Observed resistance proportion") +
    ggplot2::theme_classic(base_family = "Arial", base_size = 10) +
    ggplot2::theme(legend.position = "none")
}

