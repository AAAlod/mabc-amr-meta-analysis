figure_scripts <- list.files(file.path(PROJECT_ROOT, "R", "figures"), pattern = "\\.R$", full.names = TRUE)
invisible(lapply(sort(figure_scripts), source, local = .GlobalEnv))

save_publication_figure <- function(plot, stem, width_mm = 180, height_mm = 120) {
  check_packages(c("ggplot2"))
  tiff_path <- file.path(PROJECT_ROOT, "figures", paste0(stem, ".tiff"))
  pdf_path <- file.path(PROJECT_ROOT, "figures", paste0(stem, ".pdf"))
  ggplot2::ggsave(tiff_path, plot = plot, width = width_mm, height = height_mm,
                  units = "mm", dpi = 600, compression = "lzw", bg = "white")
  ggplot2::ggsave(pdf_path, plot = plot, width = width_mm, height = height_mm,
                  units = "mm", device = grDevices::cairo_pdf, bg = "white")
  c(tiff = tiff_path, pdf = pdf_path)
}

