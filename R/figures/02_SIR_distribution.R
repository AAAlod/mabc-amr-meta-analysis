plot_sir_distribution <- function(results) {
  palette <- c(susceptible = "#009E73", intermediate = "#E69F00", resistant = "#D55E00", nonsusceptible = "#CC79A7")
  ggplot2::ggplot(results, ggplot2::aes(x = Pooled_estimate, y = Drug, color = Outcome, shape = Outcome)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = CI_lower, xmax = CI_upper), orientation = "y", width = 0.16, position = ggplot2::position_dodge(width = 0.55)) +
    ggplot2::geom_point(size = 2.4, position = ggplot2::position_dodge(width = 0.55)) +
    ggplot2::scale_color_manual(values = palette) +
    ggplot2::scale_x_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(x = "Pooled isolate proportion (95% CI)", y = NULL, color = NULL, shape = NULL) +
    ggplot2::theme_classic(base_family = "Arial", base_size = 10) +
    ggplot2::theme(legend.position = "top")
}
