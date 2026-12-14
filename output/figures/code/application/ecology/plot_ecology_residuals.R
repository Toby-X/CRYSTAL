# Run interactively with reproducibility_materials as the working directory.
# Edit INPUT_DIRECTORY to plot another saved run. This script does not fit models.
INPUT_DIRECTORY <- "output/application/ecology"
OUTPUT_DIRECTORY <- "output/figures/generated/application/ecology"
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)
required_packages <- "RColorBrewer"
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}
list2env(readRDS(file.path(INPUT_DIRECTORY, "residual_results.rds")), envir = environment())
output_dir <- OUTPUT_DIRECTORY
# A colorblind-friendly blue-white-red diverging palette on one common scale.
correlation_palette <- grDevices::colorRampPalette(
  rev(RColorBrewer::brewer.pal(11, "RdBu")),
  space = "Lab"
)(255L)

# Figure-size controls. Increase/decrease these values to tune the typography
# and legend without editing the plotting functions below.
figure_style <- list(
  main_title_cex = 2.0, # Overall title
  panel_title_cex = 1.85, # (a) and (b) panel subtitles
  legend_title_cex = 1.05, # "Residual correlation"
  legend_tick_cex = 0.95, # -1.0, -0.5, ..., 1.0
  legend_half_width = 0.62, # Half-length of the horizontal color bar
  legend_height_fraction = 0.15
)

matrix_raster <- function(x, limit, palette) {
  clipped <- pmax(-limit, pmin(limit, x))
  scaled <- (clipped + limit) / (2 * limit)
  index <- floor(scaled * (length(palette) - 1L)) + 1L
  as.raster(matrix(palette[index], nrow = nrow(x), ncol = ncol(x)))
}

draw_heatmap <- function(x, limit, title, palette) {
  old_par <- graphics::par(
    mar = c(0.4, 0.4, 4.4, 0.4),
    xaxs = "i",
    yaxs = "i",
    family = "sans"
  )
  on.exit(graphics::par(old_par), add = TRUE)

  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), asp = 1)
  graphics::rasterImage(
    matrix_raster(x, limit, palette),
    xleft = 0,
    ybottom = 0,
    xright = 1,
    ytop = 1,
    interpolate = FALSE
  )
  graphics::title(
    main = title,
    cex.main = figure_style$panel_title_cex,
    font.main = 2,
    line = 1.25
  )
}

draw_shared_color_key <- function(palette) {
  old_par <- graphics::par(
    mar = c(2.2, 5.5, 1.2, 5.5),
    xaxs = "i",
    yaxs = "i",
    family = "sans"
  )
  on.exit(graphics::par(old_par), add = TRUE)

  graphics::plot.new()
  graphics::plot.window(xlim = c(-1, 1), ylim = c(0, 1))
  gradient <- as.raster(matrix(palette, nrow = 1L))
  half_width <- figure_style$legend_half_width
  graphics::rasterImage(
    gradient,
    xleft = -half_width,
    ybottom = 0.34,
    xright = half_width,
    ytop = 0.64,
    interpolate = TRUE
  )
  graphics::rect(
    -half_width,
    0.34,
    half_width,
    0.64,
    border = "#333333",
    lwd = 0.8
  )

  ticks <- c(-1, -0.5, 0, 0.5, 1)
  tick_labels <- formatC(ticks, format = "f", digits = 1)
  graphics::axis(
    side = 1,
    at = ticks * half_width,
    labels = tick_labels,
    cex.axis = figure_style$legend_tick_cex,
    tck = -0.22,
    mgp = c(3, 0.9, 0)
  )
  graphics::mtext(
    "Residual correlation",
    side = 3,
    line = 0.1,
    cex = figure_style$legend_title_cex,
    font = 2
  )
}

draw_figure <- function() {
  graphics::layout(
    matrix(c(1, 2, 3, 3), nrow = 2L, byrow = TRUE),
    widths = c(1, 1),
    heights = c(1, figure_style$legend_height_fraction)
  )
  graphics::par(oma = c(0.3, 0, 3.3, 0), bg = "white")

  draw_heatmap(
    species_correlation,
    limit = 1.0,
    title = "Species-wise correlation",
    palette = correlation_palette
  )

  draw_heatmap(
    location_correlation,
    limit = 1.0,
    title = "Location-wise correlation",
    palette = correlation_palette
  )
  draw_shared_color_key(palette = correlation_palette)

  graphics::mtext(
    "Residual correlation structure",
    side = 3,
    outer = TRUE,
    line = 1.25,
    cex = figure_style$main_title_cex,
    font = 2
  )
}

png_file <- file.path(output_dir, "eco_residual_correlations_publication.png")
pdf_file <- file.path(output_dir, "eco_residual_correlations_publication.pdf")

if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(
    png_file,
    width = 3900,
    height = 2300,
    units = "px",
    res = 300,
    background = "white"
  )
} else {
  grDevices::png(
    png_file,
    width = 3900,
    height = 2300,
    res = 300,
    bg = "white",
    type = "cairo"
  )
}
draw_figure()
grDevices::dev.off()

grDevices::pdf(
  pdf_file,
  width = 13,
  height = 7.67,
  family = "Helvetica",
  useDingbats = FALSE,
  bg = "white"
)
draw_figure()
grDevices::dev.off()

message("Wrote: ", png_file)
message("Wrote: ", pdf_file)
message(
  "Data dimensions: ", nrow(species_by_location), " species x ",
  ncol(species_by_location), " locations"
)
