# =============================================================================
# Images/figures_4_5/make_figure4.R -- paper Figure 4 (stress / TIA1 / YBX3)
# -----------------------------------------------------------------------------
#   A  Stressed vs unstressed cells: SG competent | SG incompetent (B vs log2FC)
#   B  TIA1 RNA binding maps (left column):  shRNA / with SG / without SG
#   C  YBX3 RNA binding maps (right column): shRNA / with SG / without SG
#
# Source chunks: panel A is SG_Paper_FigCode.Rmd, "Figure 11 / A" (line ~4825),
# reproduced here including its xlim(-2,2), dashed guides at +/-0.5 and B = 0,
# and its seven highlighted genes. Panels B and C are eCLIPSE_full() driven from
# eCLIPSE_Analysis.Rmd ("Image Pannels", line ~3034).
#
# Which splicing table feeds which map column was confirmed from the event
# counts printed in the published figure: columns 2 and 3 share their totals
# across BOTH RBPs (259/1781/352 and 272/1640/480), so those columns use the
# shared AllwSG / AllwoSG tables, while column 1 uses each RBP's own shRNA table.
#
# Run from the CHARM repo root:   source("Images/figures_4_5/make_figure4.R")
# =============================================================================

source("Images/figures_4_5/_figure_common.R")

RBPS       <- c("TIA1", "YBX3")     # one row of maps each
# Checked against the 36 published counts: dPSI 0.1 with the original
# VastDB event filter (see use_published_event_filter()) reproduces all six
# maps exactly -- except TIA1 shRNA, whose published totals (166/1938/403)
# come from a different TIA1 table than TIA1_Vulcan_all.txt (see README).
PSI_THRESH <- 0.1
LFC_LINES  <- c(-0.5, 0.5)          # dashed log2FC guides in panel A
XLIM_A     <- c(-2, 2)
# Only TIA1 and YBX3, as in the published panel (Alex's chunk also labelled
# DDX3X, KHSRP, PCBP1, QKI and RBM15).
HIGHLIGHT  <- c("TIA1", "YBX3")

# AllwSG.txt also ships with this repo, so fall back to it if neither
# data_fig4_5/ nor SGPAPER has a copy.
allwsg_path <- function() {
  p <- data_file("AllwSG.txt")
  if (file.exists(p)) p else file.path(CHARM_ROOT, "example_data", "AllwSG.txt")
}

# -- 1. inputs -----------------------------------------------------------------
# All in Images/figures_4_5/data_fig4_5/. Originals (under PROJECTS_ROOT):
#   eCLIPSE_BigExon.csv <- StressGranules/AS.WC_Transcriptome/eCLIPSE/eCLIPSE_BigExon.csv
#   TIA1_Vulcan_all.txt <- StressGranules/AS.WC_Transcriptome/shRNAExp/TIA1/Vulcan_all.txt
#   YBX3_Vulcan_all.txt <- StressGranules/AS.WC_Transcriptome/shRNAExp/YBX3/Vulcan_all.txt
#   AllwSG.txt          <- StressGranules/SGPAPER/Protein Stuff/AllwSG.txt
#   AllwoSG.txt         <- StressGranules/SGPAPER/Protein Stuff/AllwoSG.txt
#   dsRNAExp.txt        <- StressGranules/SGPAPER/Protein Stuff/dsRNAExp.txt     (SG competent)
#   dsRNAExp_wo.txt     <- StressGranules/SGPAPER/Protein Stuff/dsRNAExp_wo.txt  (SG incompetent)
message("\n[1/5] checking inputs")
check_data(c("eCLIPSE_BigExon.csv", "TIA1_Vulcan_all.txt", "YBX3_Vulcan_all.txt",
             "AllwSG.txt", "AllwoSG.txt", "dsRNAExp.txt", "dsRNAExp_wo.txt"))

# -- 2. code -------------------------------------------------------------------
message("\n[2/5] loading eCLIPSE_full()")
load_functions(file.path(CHARM_ROOT, "eCLIPSE", "eCLIPSE_plotting_functions.Rmd"))
retune_map_text(label_size = 5.0)   # two-line count labels, ~14 pt bold (as in Fig 5)
use_published_event_filter()       # needed for the published counts, as in Fig 5

# -- 3. panel A ----------------------------------------------------------------
message("\n[3/5] panel A -- volcanoes")

volcano_panel <- function(path, subtitle) {
  d  <- read_expr_table(path)
  hi <- d[d$gene %in% HIGHLIGHT, , drop = FALSE]
  if (!nrow(hi))
    warning("None of the highlighted genes found in ", basename(path), call. = FALSE)
  ggplot(d, aes(logFC, B)) +
    geom_point(colour = "#CCCCCC") +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_vline(xintercept = LFC_LINES, linetype = "dashed") +
    geom_point(data = hi, colour = "#A10702", size = 4) +
    ggrepel::geom_label_repel(data = hi, aes(label = gene), colour = "#A10702",
                              segment.color = "#A10702", fontface = "italic",
                              size = CHARM_GEOM_TEXT, family = CHARM_FONT,
                              point.padding = 0.5, max.overlaps = 20) +
    xlim(XLIM_A) +
    labs(title = "Stressed Cells vs Unstressed Cells", subtitle = subtitle,
         x = expression(Log[2]~"Fold-Change"), y = "B-Statistic") +
    theme_charm()
}

panelA <- ggarrange(
  volcano_panel(data_file("dsRNAExp.txt"),    "SG Competent"),
  volcano_panel(data_file("dsRNAExp_wo.txt"), "SG Incompetent"),
  ncol = 2, nrow = 1
)

# -- 4. panels B and C ---------------------------------------------------------
message("\n[4/5] panels B and C -- binding maps (6 renders, slow)")
as_wsg  <- read_as_table(allwsg_path())
as_wosg <- read_as_table(data_file("AllwoSG.txt"))
bind    <- read_binding_matrix()

map_row <- function(rbp) {
  conditions <- list(
    list(tab = shrna_table(rbp), title = "shRNA"),
    list(tab = as_wsg,           title = "with SG"),
    list(tab = as_wosg,          title = "without SG")
  )
  cols <- lapply(conditions, function(cond) {
    message("    ", rbp, " -- ", cond$title)
    binding_map_panel(bind, cond$tab, rbp, cond$title, PSI_THRESH)
  })
  # One column per RBP (3 rows), as in Figure 5: two maps across instead of
  # three is what lets the figure be 12 in wide and the text print larger.
  ggarrange(plotlist = cols, ncol = 1, nrow = 3)
}
panelB <- map_row(RBPS[1])
panelC <- map_row(RBPS[2])

# -- 5. assemble ---------------------------------------------------------------
message("\n[5/5] assembling")
# 12 in wide (was 18): scaled to the A4 text width, 15 pt text now prints at
# ~8.4 pt instead of ~5.6 pt. Heights in inches: volcanoes 4.5, maps 3 x 3.
# No panel letters, as in Figure 5 -- added when the figure is laid out.
FIG_W  <- 12
GAP_A  <- 0.5    # empty space (in) between panel A and panels B/C
FIG_H  <- 14 + GAP_A   # grown by the gap, so nothing else shrinks
GAP_BC <- 0.08   # empty column between B and C, as a fraction of one map's width
figure4 <- ggarrange(panelA, NULL,
                     ggarrange(panelB, NULL, panelC, ncol = 3, widths = c(1, GAP_BC, 1)),
                     ncol = 1, heights = c(4.5, GAP_A, 9.5))

report_print_size("Figure4.png", FIG_W, FIG_H)
save_figure(figure4, "Figure4.png", width = FIG_W, height = FIG_H)
