plot_primary_pooled_resistance <- function(results) {
  ggplot2::ggplot(results, ggplot2::aes(x = Pooled_estimate, y = stats::reorder(Drug, Pooled_estimate))) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = CI_lower, xmax = CI_upper), orientation = "y", width = 0.18, linewidth = 0.5, color = "#1F4E78") +
    ggplot2::geom_point(size = 2.5, color = "#0072B2") +
    ggplot2::scale_x_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(x = "Pooled resistance proportion (95% CI)", y = NULL) +
    ggplot2::theme_classic(base_family = "Arial", base_size = 10) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(color = "black"))
}
