wilson_limits <- function(events, total, z = stats::qnorm(0.975)) {
  p <- events / total
  denom <- 1 + z^2 / total
  center <- (p + z^2 / (2 * total)) / denom
  half <- z * sqrt((p * (1 - p) + z^2 / (4 * total)) / total) / denom
  cbind(lower = pmax(0, center - half), upper = pmin(1, center + half))
}

plot_endpoint_forest <- function(data, title = NULL) {
  ci <- wilson_limits(data$R, data$N)
  d <- data |>
    dplyr::mutate(proportion = R / N, lower = ci[, 1], upper = ci[, 2],
                  base_label = paste0(Canonical_Study_ID, " (", R, "/", N, ")"),
                  duplicated_base = duplicated(base_label) | duplicated(base_label, fromLast = TRUE),
                  label = dplyr::if_else(
                    duplicated_base,
                    paste0(base_label, " — ", Cohort_ID),
                    base_label
                  ),
                  duplicated_label = duplicated(label) | duplicated(label, fromLast = TRUE),
                  label = dplyr::if_else(
                    duplicated_label,
                    paste0(label, " — ", Endpoint_ID),
                    label
                  )) |>
    dplyr::arrange(proportion, label) |>
    dplyr::mutate(label = factor(label, levels = unique(label)))
  ggplot2::ggplot(d, ggplot2::aes(x = proportion, y = label)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), orientation = "y", width = 0.15, linewidth = 0.4, color = "#666666") +
    ggplot2::geom_point(ggplot2::aes(shape = Analysis_Level), size = 2.1, color = "#0072B2") +
    ggplot2::scale_x_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(title = title, x = "Observed resistance proportion (95% Wilson CI)", y = NULL, shape = "Analysis level") +
    ggplot2::theme_classic(base_family = "Arial", base_size = 9)
}

plot_subspecies_forest <- function(data, drug = "CLR", reading_group = "Extended_D14") {
  d <- data |>
    dplyr::filter(Drug == drug, Analysis_Level %in% c("abscessus", "massiliense", "bolletii"),
                  CLR_Reading_Group == reading_group)
  plot_endpoint_forest(d, paste0(drug, " resistance by MABC subspecies"))
}
