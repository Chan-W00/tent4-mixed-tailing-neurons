# Figure 6, MPRA individual reporter assay (user, 2026-10-13): reporter mRNA (mCherry / Gapdh, RT-qPCR) after RG7834
# vs DMSO, wild-type and CNGG(N)-mutant 3'UTR fragments. One panel, DMSO and RG7834 bars per reporter, DMSO = 1.
# Sources (read only):
#   Desktop/Prism_claude/fig6_individual_reporter.prism  grouped table, y +/- format: Ddn-18 WT/Mut, Ddn-21 WT/Mut,
#     Acap3-8 WT; per group mean, +error, -error (the qPCR software's expression and error-bar lengths). NO P values.
#   ../data/reporter_qpcr_Git1_16_2026-10-13.tsv  the user's pasted CFX export for Git1-16 WT and Mut (with P).
# Acap3-8 Mut: added 2026-10-18 from ../data/reporter_qpcr_Acap3_8_2026-10-18.tsv (was kept empty until then).
# Backbone: the four test reporters carry NO WPRE (user, confirmed 2026-10-20), so their RG7834 response comes from the
# 3'UTR fragment alone - the Ctrl pair measures the backbone itself (WPRE = positive control, Empty = bare backbone).
# FINAL 100 x 30 with the short Ctrl ticks "WPRE" / "Empty" (user, 2026-10-20); CTRL_LAB=pm writes +WPRE / -WPRE but
# those two labels touch even at 110 mm.
# Stars only where an exported P exists; reporters without P carry nothing until the values are supplied.
# Style: house qPCR bars - Arial 7 pt, 0.5 pt lines, DMSO #E0E0E0 / RG7834 #7B2CBF, black outlines, gene part italic.
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path("..", "_rebuild"))
# archive 2026-11-04: the values table was written straight to ../stats, i.e. back into the panel
# folder, while the figures already went to _rebuild. Now it follows the figures. STATS_DIR overrides.
STATSD <- Sys.getenv("STATS_DIR", file.path(OUTR, "stats"))
dir.create(STATSD, recursive = TRUE, showWarnings = FALSE)
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
setwd(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))))
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
W <- c(args[1], 100)[!is.na(c(args[1], 100))][1]; H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]   # 100 x 30 since the Ctrl pair joined (user, 2026-10-20)
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 5.5; LINE_PT <- 0.5
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
FILL <- c(DMSO = "#E0E0E0", RG7834 = "#7B2CBF")
PRISM <- "DATA_ROOT/inputs/Desktop/Prism_claude/fig6_individual_reporter.prism"

# ---- Prism grouped table ----
tmp <- file.path(tempdir(), "fig6_reporter"); unlink(tmp, recursive = TRUE); dir.create(tmp)
unzip(PRISM, exdir = tmp)
pr <- fread(list.files(file.path(tmp, "data", "tables"), "data.csv$", recursive = TRUE, full.names = TRUE)[1],
            header = FALSE)[V1 != ""]
setnames(pr, c("label", "D", "D_up", "D_dn", "R", "R_up", "R_dn"))
a <- rbind(pr[, .(label, Group = "DMSO", Expression = D, Lower = D - D_dn, Upper = D + D_up, P = NA_real_)],
           pr[, .(label, Group = "RG7834", Expression = R, Lower = R - R_dn, Upper = R + R_up, P = NA_real_)])
a[, `:=`(reporter = sub("(WT|Mut)$", "", label), allele = sub(".*(WT|Mut)$", "\\1", label))]
# ---- Git1-16 CFX export ----
g <- fread("../data/reporter_qpcr_Git1_16_2026-10-13.tsv")[Target == "mCherry"]
g[, `:=`(reporter = "Git1-16", allele = fifelse(grepl("mut", Group), "Mut", "WT"),
         Group = fifelse(grepl("(DMSO|_D)$", Group), "DMSO", "RG7834"))]
# ---- Acap3-8 Mut CFX export (user, 2026-10-18: "MPRA qPCR"). The groups are named only "Acap3-8_DMSO / _RG7834"; read as
# the MUTANT because the WT is already in the Prism table (RG7834 0.673) and this run gives 1.185 - the slot the user had
# kept empty for the pending Mut experiment. Its Thra rows (endogenous target, RG7834 0.424, p 2e-4) confirm the drug
# worked in that run; not drawn.
m <- fread("../data/reporter_qpcr_Acap3_8_2026-10-18.tsv")[Target == "mCherry"]
m[, `:=`(reporter = "Acap3-8", allele = "Mut", Group = fifelse(grepl("DMSO$", Group), "DMSO", "RG7834"))]
# ---- backbone controls (user, 2026-10-20). Two "Empty" reporters, i.e. no 3'UTR fragment:
#   WPRE   the backbone that still carries WPRE - the user states the reporter target here IS the WPRE element
#   Empty  the same backbone without WPRE
# The WPRE- run labels its arms "Veh" / "Inh" = DMSO / RG7834.
ctl <- rbindlist(lapply(c(WPRE = "WPREpos", Empty = "WPREneg"), function(tag)
  fread(sprintf("../data/reporter_qpcr_empty_%s_2026-10-20.tsv", tag))[Target == "mCherry"]), idcol = "reporter")
ctl[, `:=`(allele = fifelse(grepl("pos", Group), "WPREpos", "WPREneg"), reporter = "Ctrl",
           Group = fifelse(grepl("DMSO$", Group), "DMSO", "RG7834"))]
d <- rbind(a[, .(reporter, allele, Group, Expression, Lower, Upper, P)],
           g[, .(reporter, allele, Group, Expression, Lower, Upper, P)],
           m[, .(reporter, allele, Group, Expression, Lower, Upper, P)],
           ctl[, .(reporter, allele, Group, Expression, Lower, Upper, P)])
# ---- exported P values for reporters whose bars come from the Prism table (user, 2026-10-20). The CFX export of the
# same run: its mCherry expression and error bars must equal the Prism values (checked), only P is taken. The other
# targets in these exports (Kifc2 / Thra = that batch's positive control, Tbp = negative control) are not drawn.
PSUP <- c("Ddn-18|WT" = "../data/reporter_qpcr_Ddn_18_WT_2026-10-20.tsv",
          "Ddn-18|Mut" = "../data/reporter_qpcr_Ddn_18_Mut_2026-10-20.tsv",
          "Acap3-8|WT" = "../data/reporter_qpcr_Acap3_8_WT_2026-10-20.tsv",
          "Ddn-21|WT" = "../data/reporter_qpcr_Ddn_21_WT_2026-10-20.tsv",
          "Ddn-21|Mut" = "../data/reporter_qpcr_Ddn_21_Mut_2026-10-20.tsv")
for (k in names(PSUP)) {
  x <- fread(PSUP[[k]])[Target == "mCherry" & Control != "C"]; ra <- strsplit(k, "|", fixed = TRUE)[[1]]   # the treated row (group names differ per export)
  i <- which(d$reporter == ra[1] & d$allele == ra[2] & d$Group == "RG7834")
  stopifnot(length(i) == 1, abs(d$Expression[i] - x$Expression) < 1e-5, abs(d$Lower[i] - x$Lower) < 1e-5)
  d$P[i] <- x$P
}
REP <- c("Ddn-18", "Ddn-21", "Git1-16", "Acap3-8")   # Acap3-8 last (user, 2026-10-13)
# the two backbone controls are their own group "Ctrl", FIRST and spaced like any other reporter (user, 2026-10-20)
ALL <- c("Ctrl", REP); ALLELES <- c("WPREpos", "WPREneg", "WT", "Mut")
# tick labels inside the Ctrl group; "+WPRE"/"-WPRE" (CTRL_LAB=pm) collide at 100 mm - they need ~110 mm
CTRL_TICK <- if (Sys.getenv("CTRL_LAB", "short") == "pm") c(WPREpos = "+WPRE", WPREneg = "−WPRE") else
             c(WPREpos = "WPRE", WPREneg = "Empty")
GENE_GAP <- as.numeric(Sys.getenv("GENE_GAP", "0.3"))   # extra slots between reporters (user: smaller than the 0.6 before)
slots <- rbind(data.table(reporter = "Ctrl", allele = names(CTRL_TICK)),
               CJ(reporter = REP, allele = c("WT", "Mut"), sorted = FALSE))
slots[, `:=`(reporter = factor(reporter, ALL), allele = factor(allele, ALLELES))]
setorder(slots, reporter, allele)
slots[, slot := .I]
slots[, xc := slot + (as.integer(reporter) - 1) * GENE_GAP]
# CTRL_SPREAD (slots): the WPRE bar pair moves that far left, so 'WPRE' and 'Empty' (7 pt, 7.4 / 7.0 mm) do not touch
# at 87 mm (user 2026-10-20: E 87 mm wide); the other reporters keep the normal spacing
slots[reporter == "Ctrl" & allele == "WPREpos", xc := xc - as.numeric(Sys.getenv("CTRL_SPREAD", 0))]
slots[, tick := fifelse(reporter == "Ctrl", CTRL_TICK[as.character(allele)], as.character(allele))]
d <- merge(slots, d[, `:=`(reporter = factor(reporter, ALL), allele = factor(allele, ALLELES))],
           by = c("reporter", "allele"), all.x = TRUE)
d[, Group := factor(Group, names(FILL))]
# PROVISIONAL stars (user, 2026-10-13: "draw the stars the original had until I send the data sheet"): the Prism graph
# carries five hand-placed text labels and no P values - three "✱✱✱✱" and two "ns". Assigned to the five Prism
# reporters as WT = ✱✱✱✱ (Ddn-18, Ddn-21, Acap3-8; RG7834 0.58-0.67) and Mut = ns (Ddn-18, Ddn-21; 1.19, 0.92) - the
# only assignment consistent with the values; the labels' positions in the graph were not decoded. Replace with the
# exported P values when the sheet arrives (then delete this block).
PRISM_LAB <- data.table(reporter = factor(c("Ddn-18", "Ddn-21", "Acap3-8", "Ddn-18", "Ddn-21"), ALL),
                        allele = factor(c("WT", "WT", "WT", "Mut", "Mut"), ALLELES),
                        lab_prism = c("****", "****", "****", "ns", "ns"))
d <- merge(d, PRISM_LAB, by = c("reporter", "allele"), all.x = TRUE)
# 2026-10-20: all ten comparisons now carry an exported P, so lab_prism is never drawn (kept in the csv as the record;
# it overstated Ddn-18 WT and Acap3-8 WT, both **** in the Prism graph but ** by their exports)
stopifnot(d[Group == "RG7834", all(!is.na(P))])
fwrite(d[order(slot, Group)], file.path(STATSD, "fig6_reporter_values.csv"))
cat("empty slots:", paste(d[is.na(Group), paste(reporter, allele)], collapse = ", "), "\n")
cat("no P supplied:", paste(unique(d[Group == "RG7834" & is.na(P), paste(reporter, allele)]), collapse = ", "), "\n")

STAR_OFF <- as.numeric(Sys.getenv("STAR_OFF", "0.2")); NS_OFF <- as.numeric(Sys.getenv("NS_OFF", "0.2"))   # data units above the line
BW <- 0.3; DODGE <- 0.21   # user: a visible gap between the DMSO and RG7834 bar of a pair (0.12 of a slot)
d[, x := xc + fifelse(Group == "DMSO", -DODGE, DODGE)]
stars <- function(p) if (is.na(p)) "" else if (p < 1e-4) strrep(STAR, 4) else if (p < 1e-3) strrep(STAR, 3) else
  if (p < 0.01) strrep(STAR, 2) else if (p < 0.05) STAR else "ns"
YMAX <- 1.55   # room for the stars above Ddn-18 Mut (1.29); the legend sits above the panel
st <- d[Group == "RG7834" & !is.na(P), .(xc, lab = vapply(P, stars, ""), y = max(d[xc == .BY$xc, Upper], na.rm = TRUE) + 0.08), by = xc]
st <- rbind(st[, .(xc, lab)],
            unique(d[Group == "RG7834" & is.na(P) & !is.na(lab_prism), .(xc, lab = vapply(lab_prism, function(l)
              if (l == "ns") "ns" else strrep(STAR, nchar(l)), ""))]))
st <- d[!is.na(Group), .(top = max(Upper)), by = xc][st, on = "xc"][, y := max(top) + 0.08]   # one height for every comparison (user, 2026-10-18)
# legend key = a fixed 1.6-mm square (the default key fills the whole key cell, which the 7-pt text makes taller than wide)
KEY_MM <- 1.6
draw_key_square <- function(data, params, size) grid::rectGrob(width = grid::unit(KEY_MM, "mm"), height = grid::unit(KEY_MM, "mm"),
  gp = grid::gpar(fill = data$fill, col = "black", lwd = LINE_PT / 0.75))
p <- ggplot(d[!is.na(Group)], aes(x, Expression)) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = lw(0.35), colour = "grey55") +
  geom_col(aes(fill = Group), width = BW, colour = "black", linewidth = lw(LINE_PT), key_glyph = draw_key_square) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = BW * 0.45, linewidth = lw(LINE_PT)) +
  geom_segment(data = st, aes(x = xc - DODGE, xend = xc + DODGE, y = y, yend = y), inherit.aes = FALSE, linewidth = lw(LINE_PT)) +
  # placed by the glyph CENTRE (vjust 0.5) at a fixed offset above the line - a bottom-anchored vjust put "✱" and "✱✱✱✱"
  # at different heights (Segoe UI Symbol reports different extents for them) (user, 2026-10-18: "match the positions")
  geom_text(data = st, aes(xc, y + ifelse(lab == "ns", NS_OFF, STAR_OFF), label = lab), inherit.aes = FALSE, vjust = 0.5,
            family = ifelse(st$lab == "ns", FONT, STAR_FONT), size = pt(SMALL_PT)) +
  scale_fill_manual(values = FILL, name = NULL) +
  scale_x_continuous(breaks = slots$xc, labels = slots$tick, expand = c(0, 0),
                     limits = range(slots$xc) + c(-0.6, 0.6)) +
  scale_y_continuous(breaks = c(0, 0.5, 1, 1.5), labels = c("0", "", "1", ""), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, YMAX), clip = "off") +
  labs(x = NULL, y = "RNA level (a.u.)") +   # mCherry / Gapdh; "Reporter mRNA (a.u.)" ran past the 30-mm axis
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        legend.position = "top", legend.justification = "center", legend.box.spacing = unit(2.2, "mm"),   # centred (user), above the panel: inside it covered the stars
        legend.direction = "horizontal", legend.text = element_text(size = FONT_PT, margin = margin(l = 0.6, r = 1.5, unit = "mm")),
        legend.key.width = unit(1.6, "mm"), legend.key.height = unit(1.6, "mm"),   # square keys (user)
        # transparent legend box: its white background was drawn over the stars and cut their tops (user, 2026-10-18).
        # (These two settings had been swallowed by the comment above.)
        legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(1, 1, 6.5, 0.5, "mm"))
# reporter names under the WT / Mut labels, gene part italic
lab_y <- -0.44 * YMAX   # reporter names; the rule sits 0.1 x YMAX above them, clear of the WT / Mut labels
for (i in seq_along(ALL)) {
  xm <- mean(slots[reporter == ALL[i], xc]); parts <- strsplit(ALL[i], "-")[[1]]
  lab <- if (ALL[i] == "Ctrl") "'Ctrl'" else sprintf("italic('%s')*'-%s'", parts[1], parts[2])
  p <- p + annotate("text", x = xm, y = lab_y, label = lab, parse = TRUE,
                    size = pt(FONT_PT), family = FONT, vjust = 1) +
    annotate("segment", x = min(slots[reporter == ALL[i], xc]) - 0.3, xend = max(slots[reporter == ALL[i], xc]) + 0.3,
             y = lab_y + 0.1 * YMAX, yend = lab_y + 0.1 * YMAX, linewidth = lw(LINE_PT))
}
nm <- sprintf("Fig6_MPRA_reporter_qPCR_%gx%gmm", W, H)
# archive 2026-11-04: removed a dir.create of ../png and ../pdf - leftover from when this script
# wrote into the panel folder. The output dirs under OUTR are created at the top.
ggsave(file.path(OUTR, "png", paste0(nm, ".png")), p, width = W, height = H, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
SVG <- tempfile(fileext = ".svg")
ggsave(SVG, p, width = W, height = H, units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(SVG, file.path(OUTR, "pdf", paste0(nm, ".pdf"))); cat("wrote", nm, "\n")
if (Sys.getenv("KEEP_SVG") == "1") file.copy(SVG, file.path(OUTR, "svg", paste0(nm, ".svg")), overwrite = TRUE)   # KEEP_SVG=1 (2026-10-23): keep the svg the pdf is made from
