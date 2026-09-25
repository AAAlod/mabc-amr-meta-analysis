plot_risk_of_bias_summary <- function(item_summary) {
  palette <- c(Yes = "#009E73", No = "#D55E00", Unclear = "#E69F00", `Not applicable` = "#999999")
  ggplot2::ggplot(item_summary, ggplot2::aes(x = proportion, y = item, fill = judgement)) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::scale_x_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::scale_fill_manual(values = palette, na.value = "#CCCCCC") +
    ggplot2::labs(x = "Proportion of studies", y = NULL, fill = "Judgement") +
    ggplot2::theme_classic(base_family = "Arial", base_size = 10) +
    ggplot2::theme(legend.position = "top")
}

plot_risk_of_bias_traffic_light <- function(study_jbi) {
  item_cols <- intersect(paste0("Q", 1:9), names(study_jbi))
  long <- study_jbi |>
    dplyr::select(Canonical_Study_ID, dplyr::all_of(item_cols)) |>
    tidyr::pivot_longer(dplyr::all_of(item_cols), names_to = "item", values_to = "judgement") |>
    dplyr::mutate(
      Canonical_Study_ID = factor(
        Canonical_Study_ID,
        levels = rev(unique(Canonical_Study_ID))
      )
    )
  palette <- c(Yes = "#009E73", No = "#D55E00", Unclear = "#E69F00", `Not applicable` = "#999999")
  ggplot2::ggplot(long, ggplot2::aes(x = item, y = Canonical_Study_ID, fill = judgement)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.1) +
    ggplot2::scale_fill_manual(values = palette, na.value = "#CCCCCC") +
    ggplot2::labs(x = NULL, y = NULL, fill = "Judgement") +
    ggplot2::theme_minimal(base_family = "Arial", base_size = 7) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(), legend.position = "top")
}
