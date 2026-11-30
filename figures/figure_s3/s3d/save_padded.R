# Draw a ggplot at its own width (w_draw mm) on a wider white canvas (w_canvas mm), centred, and write PNG (600 dpi),
# SVG and PDF (from the SVG). Used when a heatmap loses a column but the panel must keep its size and the cells their
# size (user, 2026-10-13): centred on the canvas, the spare width split equally left and right (user: centre it).
save_padded <- function(p, png_file, svg_file, pdf_file, w_draw, w_canvas, h, font = "Arial") {
  draw <- function() {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(x = 0.5, width = grid::unit(w_draw, "mm"), just = "centre"))
    print(p, newpage = FALSE); grid::popViewport()
  }
  ragg::agg_png(png_file, width = w_canvas, height = h, units = "mm", res = 600, background = "white"); draw(); grDevices::dev.off()
  svglite::svglite(svg_file, width = w_canvas / 25.4, height = h / 25.4, system_fonts = list(sans = font), bg = "white"); draw(); grDevices::dev.off()
  rsvg::rsvg_pdf(svg_file, pdf_file)
  invisible(NULL)
}
