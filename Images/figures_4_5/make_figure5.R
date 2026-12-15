# =============================================================================
# Images/figures_4_5/make_figure5.R -- paper Figure 5 (U2AF1 / U2AF2)
# -----------------------------------------------------------------------------
#   A  U2AF1 RNA binding maps, under RBM39 / U2AF1 / U2AF2 knockdown
#   B  U2AF2 RNA binding maps, under the same three knockdowns
#   C  Pairwise Pearson's r between the chi-squared binding tracks
#      (increased | decreased events)
#   D  dPSI-vs-dPSI scatter for the three knockdown pairs
#
# Source chunks: panels A-C from eCLIPSE_Analysis.Rmd ("Binding profile
# similarity", line ~3521); panel D from VerenaAS_script.Rmd ("RBM39 vs
# Candidates", line ~645).
#
# Run from the CHARM repo root:   source("Images/figures_4_5/make_figure5.R")
# =============================================================================

source("Images/figures_4_5/_figure_common.R")

BINDING_RBPS <- c("U2AF1", "U2AF2")   # rows A and B: whose eCLIP is profiled
# dPSI cut-off separating decreased / unchanged / increased events.
# 0.1 for every knockdown, in the maps (A, B) and in panel C, as the legend
# states (decided Dec 2026 with Alex).
# Note: the published V3 figure had the RBM39 map row at 0.05 (that is what
# reproduces its counts exactly: 0.05 gives RBM39 699 / 635 / 223 events).
# At 0.1 the RBM39 row has fewer decreased/increased events and its counts
# differ from V3; the U2AF1 / U2AF2 rows and panel C are unchanged.
PSI_THRESH   <- c(RBM39 = 0.1, U2AF1 = 0.1, U2AF2 = 0.1)    # maps, per knockdown
PSI_THRESH_C <- c(RBM39 = 0.1,  U2AF1 = 0.1, U2AF2 = 0.1)   # panel C
# x, y, title. All three read "<y axis> vs <x axis>". The published figure's
# third panel is titled "U2AF1 vs U2AF2", but its own axes (y = U2AF2,
# x = U2AF1) and the figure legend ("U2AF2 KD (y-axis) versus U2AF1 KD
# (x-axis)") both say otherwise -- that title is a typo, corrected here.
PAIRS <- list(list(x = "RBM39", y = "U2AF1", title = "U2AF1 vs RBM39"),
              list(x = "RBM39", y = "U2AF2", title = "U2AF2 vs RBM39"),
              list(x = "U2AF1", y = "U2AF2", title = "U2AF2 vs U2AF1"))

# ---- print sizing ------------------------------------------------------------
# One figure, exported at the size that makes its text as large as it can be on
# an A4 page without panels colliding. 12 x 17.5 in fills the page (6.69 x 9.75)
# and prints the maps at ~8.4 pt and the C/D text at ~7.8 pt -- against ~4.5 pt
# for the old 18 x 19 in sheet. The limit is not arithmetic: below ~6 in per
# map the count labels and the heatmap numbers start to collide.
FIG_W <- 14
FIG_H <- 20

# Highlighted events in panel D. Alex's chunk colours two events; the published
# panel does not show them, so this is empty by default. Set to
# c("HsaEX0062941", "HsaINT0034548") to restore his version.
HIGHLIGHT_EVENTS <- character(0)

# -- 1. inputs -----------------------------------------------------------------
# All four live in Images/figures_4_5/data_fig4_5/. Originals (under PROJECTS_ROOT):
#   eCLIPSE_BigExon.csv  <- StressGranules/AS.WC_Transcriptome/eCLIPSE/eCLIPSE_BigExon.csv
#   RBM39_Vulcan_all.txt <- JesusGil/SplicingPerSe/NEW_VulcanTable_rbm39_prol.txt
#   U2AF1_Vulcan_all.txt <- StressGranules/AS.WC_Transcriptome/shRNAExp/U2AF1/Vulcan_all.txt
#   U2AF2_Vulcan_all.txt <- StressGranules/AS.WC_Transcriptome/shRNAExp/U2AF2/Vulcan_all.txt
message("\n[1/6] checking inputs")
check_data(c("eCLIPSE_BigExon.csv", "RBM39_Vulcan_all.txt",
             "U2AF1_Vulcan_all.txt", "U2AF2_Vulcan_all.txt"))

# -- 2. code + data ------------------------------------------------------------
message("\n[2/6] loading eCLIPSE_full() and the knockdown tables")
load_functions(file.path(CHARM_ROOT, "eCLIPSE", "eCLIPSE_plotting_functions.Rmd"))
retune_map_text(label_size = 5.0)   # count labels ~14 pt bold, just under the 15 pt map text
use_published_event_filter()   # see _figure_common.R -- needed for the published counts

KD_FILES <- list(
  RBM39 = read_as_table(data_file("RBM39_Vulcan_all.txt")),  # from JesusGil/
  U2AF1 = read_as_table(data_file("U2AF1_Vulcan_all.txt")),
  U2AF2 = read_as_table(data_file("U2AF2_Vulcan_all.txt"))
)
bind <- read_binding_matrix()

# -- 3. panels A and B ---------------------------------------------------------
# eCLIPSE_full() titles each map paste0(rnaBP, " RNA Binding Map - ", title),
# which is why title is "<KD> - shRNA".
message("\n[3/6] panels A and B -- binding maps (6 renders, slow)")
map_row <- function(rnaBP) {
  cols <- lapply(names(KD_FILES), function(kd) {
    message("    ", rnaBP, " binding over ", kd, " KD events")
    binding_map_panel(bind, KD_FILES[[kd]], rnaBP, paste0(kd, " - shRNA"), PSI_THRESH[[kd]])
  })
  # One column per binding RBP: the six maps read as 3 rows (KD) x 2 cols (RBP).
  # Narrower than 3-across, which is what lets the whole figure be exported
  # small enough for the text to come out large on the page.
  ggarrange(plotlist = cols, ncol = 1, nrow = 3)
}
panelA <- map_row(BINDING_RBPS[1])
panelB <- map_row(BINDING_RBPS[2])

# -- 4. panel C ----------------------------------------------------------------
# NOT the data/QS2_Files profiles. Each profile is the signed chi-squared track
# (1000 metagene positions) that eCLIPSE_full(plot = FALSE) returns, correlated
# pairwise. Profile names are "KD - binding RBP", e.g. "RBM39 - U2AF1".
message("\n[4/6] panel C -- correlation of binding tracks (6 more renders)")

get_profiles <- function(psi = PSI_THRESH) {
  out <- list()
  for (kd in names(KD_FILES)) for (rbp in BINDING_RBPS) {
    res <- eCLIPSE_full(rnamapfile = bind, ASfile = KD_FILES[[kd]], rnaBP = rbp,
                        PSIthreshold = psi[[kd]], pvalthreshold = 0.05,
                        metric = "EffectSize", plot = FALSE)
    if (is.null(res)) {
      message("    ", kd, " - ", rbp, ": too few events at dPSI ", psi[[kd]], ", skipped")
      next
    }
    out[[paste0(kd, " - ", rbp)]] <- res$oddsratio_data
  }
  out
}

cor_heatmap <- function(profiles, col, title) {
  M   <- sapply(profiles, function(d) as.numeric(d[[col]]))
  C   <- stats::cor(M, use = "pairwise.complete.obs", method = "pearson")
  lev <- sort(colnames(C))
  d   <- data.frame(x = factor(rep(colnames(C), times = ncol(C)), levels = lev),
                    y = factor(rep(colnames(C), each  = ncol(C)), levels = lev),
                    r = as.vector(C))
  ggplot(d, aes(x, y, fill = r)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", r)), size = CHARM_GEOM_TEXT,
              family = CHARM_FONT) +
    scale_fill_gradient2(low = "#53A2BE", mid = "white", high = "#BA3B46",
                         midpoint = 0, limits = c(-1, 1), name = "Pearson's r") +
    coord_fixed() +
    labs(title = title, x = NULL, y = NULL) +
    theme_charm() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank())
}

prof <- get_profiles(PSI_THRESH_C)
if (length(prof) < 2) stop("Fewer than 2 binding profiles -- cannot build panel C.")
heat_inc <- cor_heatmap(prof, "oddsratinc", "Increased Events")
heat_dec <- cor_heatmap(prof, "oddsratdec", "Decreased Events")
# Side by side with one shared colour bar. These are coord_fixed, so what they
# need in order not to collide is HEIGHT (see the heights= below), not width.
panelC <- ggarrange(heat_inc, heat_dec, ncol = 2,
                    common.legend = TRUE, legend = "right")

# -- 5. panel D ----------------------------------------------------------------
# "Effect Size" is the slope of the dashed least-squares line -- confirmed from
# Alex's own chunk: round(smooth.tumour$coefficients[2], 2).
message("\n[5/6] panel D -- dPSI scatters")

dpsi_scatter <- function(kd_x, kd_y, title = paste(kd_y, "vs", kd_x)) {
  m <- merge(KD_FILES[[kd_x]][, c("Event.ID", "dPSI")],
             KD_FILES[[kd_y]][, c("Event.ID", "dPSI")],
             by = "Event.ID", suffixes = c(".x", ".y"))
  m <- unique(m)
  if (nrow(m) < 3) stop("Too few shared events: ", kd_x, " vs ", kd_y, call. = FALSE)
  fit <- stats::lm(dPSI.y ~ dPSI.x, data = m)
  p <- ggplot(m, aes(x = dPSI.x, y = dPSI.y)) +
    geom_point(colour = "#CCCCCC", alpha = 0.5, size = 5) +
    geom_density_2d(colour = "#AF718A") +
    xlim(-1, 1) + ylim(-1, 1) +
    geom_abline(slope = stats::coef(fit)[2L], intercept = stats::coef(fit)[1L],
                linetype = "dashed") +
    # Both labels at fixed DATA coordinates, which is safe because the axes are
    # pinned to (-1, 1) below. npc + vjust put them a text-height apart, which is
    # not enough once the font is enlarged -- they overlapped. 0.97 vs 0.76 is a
    # fifth of the axis range, so they stay clear at any panel size.
    ggpubr::stat_cor(method = "spearman", cor.coef.name = "rho",
                     size = CHARM_GEOM_TEXT, label.x = -0.97, label.y = 0.97) +
    annotate("text", x = -0.97, y = 0.76, hjust = 0, vjust = 1,
             size = CHARM_GEOM_TEXT, family = CHARM_FONT,
             label = paste0("Effect Size = ", round(stats::coef(fit)[2L], 2))) +
    labs(title = title,
         x = paste0(kd_x, " shRNA (dPSI)"), y = paste0(kd_y, " shRNA (dPSI)")) +
    theme_charm()
  if (length(HIGHLIGHT_EVENTS)) {
    hi <- m[m$Event.ID %in% HIGHLIGHT_EVENTS, , drop = FALSE]
    if (nrow(hi)) p <- p +
      geom_point(data = hi, aes(colour = Event.ID), size = 4) +
      scale_colour_manual(values = c(HsaINT0034548 = "#7C5E00",
                                     HsaEX0062941  = "#7C0200"), name = "Event")
  }
  p
}
panelD <- ggarrange(plotlist = lapply(PAIRS, function(p) dpsi_scatter(p$x, p$y, p$title)),
                    ncol = 3, nrow = 1, common.legend = TRUE)

# -- 6. assemble ---------------------------------------------------------------
message("\n[6/6] assembling")

# heights in inches, so the shares stay meaningful if FIG_H changes:
#   maps 9.0  (3 rows)   heatmaps 5.0 (square, need the room)   scatters 3.5
# No panel letters (A-D): they are added when the figure is laid out.
# GAP_AB: empty column between A and B, as a fraction of one map's width.
GAP_AB <- 0.1
figure5 <- ggarrange(ggarrange(panelA, NULL, panelB, ncol = 3, widths = c(1, GAP_AB, 1)),
                     panelC, panelD,
                     ncol = 1, heights = c(9, 5, 3.5))

report_print_size("Figure5_01.png", FIG_W, FIG_H)
save_figure(figure5, "Figure5_01.png", FIG_W, FIG_H)
