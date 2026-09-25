plot_descriptive_funnel <- function(data, title = "Descriptive study-size plot") {
  d <- data |>
    dplyr::filter(!is.na(R), !is.na(N), N > 0) |>
    dplyr::mutate(observed_proportion = R / N, precision_proxy = sqrt(N))
  ggplot2::ggplot(d, ggplot2::aes(x = observed_proportion, y = precision_proxy)) +
    ggplot2::geom_point(alpha = 0.65, size = 1.8, color = "#0072B2") +
    ggplot2::scale_x_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(title = title, subtitle = "Exploratory display only; not a test of publication bias",
                  x = "Observed resistance proportion", y = expression(sqrt(N))) +
    ggplot2::theme_classic(base_family = "Arial", base_size = 10)
}
