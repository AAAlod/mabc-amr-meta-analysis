plot_methodological_sensitivity <- function(results) {
  d <- results |>
    dplyr::filter(!is.na(Pooled_estimate))
  ggplot2::ggplot(d, ggplot2::aes(x = Pooled_estimate, y = Sensitivity_label, color = Drug, shape = Drug)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = CI_lower, xmax = CI_upper), orientation = "y", width = 0.14, linewidth = 0.45) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::facet_wrap(~Drug, scales = "free_y") +
    ggplot2::scale_x_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    ggplot2::scale_color_viridis_d(option = "D", end = 0.85) +
    ggplot2::labs(x = "Pooled resistance proportion (95% CI)", y = NULL, color = NULL, shape = NULL) +
    ggplot2::theme_classic(base_family = "Arial", base_size = 9) +
    ggplot2::theme(legend.position = "none")
}
