# ADOPTED 2026-10-21 (Fig S4F, same row as the 70x30 KD bars): LEG_GAP_MM=2.51 PAD_T=0 PAD_B=2.58 Rscript kd_cdf_pair.R 80 30
#   -> legend 5.5 pt / 1.51-mm keys, ink 0.64-2.24 mm, panel top 4.74 mm, x axis 19.77 mm, all equal to Fig5S_shRNA_KD_efficiency_70x30mm
# Figure S5 (user, 2026-10-21): the two shZcchc14 CDFs of kd_target_cdf.R - dCKO-down and MixT-down - as ONE panel:
# the y title (CDF) and the x title once for both, one legend on top (purple entry = "Gene set", the set name sits
# inside each plot, top left); each plot keeps its own axis lines and ticks ("shared axes" = shared titles).
# Statistics are those of kd_target_cdf.R (abundance-matched background, empirical p), run here through it.
# Usage: Rscript kd_cdf_pair.R [w h]   (default 74 x 30)   env: PAD_T / PAD_B (mm) to land the panel edges on a
#   neighbour in the same row (S5: the KD bars, panel top 4.74 mm, x axis 19.77 mm), KD (default Zcchc14), GAP (mm)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUTDIR", file.path(dirname(HERE), "_rebuild"))   # archive 2026-10-23: output dir (was this code folder)
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
FIG_W <- c(args[1], 74)[!is.na(c(args[1], 74))][1]; FIG_H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]
KD <- Sys.getenv("KD", "Zcchc14"); GAP <- as.numeric(Sys.getenv("GAP", "6"))
PAD_T <- as.numeric(Sys.getenv("PAD_T", "0")); PAD_B <- as.numeric(Sys.getenv("PAD_B", "0"))
FONT <- "Arial"; SMALL_PT <- 6; LINE_PT <- 0.5; lw <- function(x) x / (.pt * 0.75)
R <- file.path(R.home("bin"), "Rscript")
one <- function(set) {
  f <- tempfile(fileext = ".rds")
  Sys.setenv(SAVE_RDS = f, COMPACT = "1", LEG = "none", KD = KD, SET = set, STAR_PT = Sys.getenv("STAR_PT", "5"),
             X_MAX = Sys.getenv("X_MAX", "3"), INSET = Sys.getenv("INSET", "0.8,0.8"))   # larger inset in the room right of 2   # system2(env=) does nothing on Windows
  rc <- system2(R, shQuote(file.path(HERE, "kd_target_cdf.R")), stdout = FALSE, stderr = FALSE)
  stopifnot(rc == 0); readRDS(f)
}
p1 <- one("codown"); p2 <- one("mtdown")
cols <- c("#BDBDBD", "#616161", "#7B2CBF")
LINE_COL <- cols; FILL <- c("#E0E0E0", "#BDBDBD", "#7B2CBF")   # read by the key glyph saved inside the plots
if (nzchar(Sys.getenv("MATCHED_COL"))) { cols[2] <- Sys.getenv("MATCHED_COL"); LINE_COL <- cols; FILL[2] <- cols[2] }   # 2026-11-03, as kd_target_cdf.R
relab <- function(p) suppressMessages(p + scale_colour_manual(values = setNames(cols, levels(p$data$group)),
  breaks = levels(p$data$group), labels = c("Others", Sys.getenv("MB_LAB", "Matched control"), "Gene set"), name = NULL,   # "Matched control" as Fig 6 / S6 (changelog 16:33)
  guide = guide_legend(nrow = 1, override.aes = list(linewidth = lw(0.75)))))
p1 <- relab(p1) + theme(plot.margin = margin(0, GAP / 2, 0, 0, "mm"))
p2 <- relab(p2) + theme(plot.margin = margin(0, 0, 0, GAP / 2, "mm"))
pp <- (p1 | p2) + plot_layout(guides = "collect", axis_titles = "collect") &
  # legend text and key height as the KD-bar legend next to it (Fig5S_shRNA_KD_efficiency: 5.5 pt, 3/4-size keys)
  theme(legend.text = element_text(size = 5.5, colour = "black", margin = margin(l = 0.5, unit = "mm")),
        legend.key.height = unit(5.5 / 6 * 2.2 * 0.75, "mm"), legend.key.width = unit(3.2, "mm"),
        legend.position = "top", legend.justification = "center", legend.key.spacing.x = unit(2, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_GAP_MM", "1.2")), "mm"))
pp <- pp + plot_annotation(theme = theme(plot.margin = margin(0.6 + PAD_T, 1.8, 0.4 + PAD_B, 0.6, "mm")))
name <- sprintf("Fig5S_KD_%s_CDF_pair_%gx%gmm", KD, FIG_W, FIG_H)
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUT, e), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), pp, width = FIG_W, height = FIG_H, units = "mm", dpi = 600,
       bg = "white", device = ragg::agg_png)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), pp, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
