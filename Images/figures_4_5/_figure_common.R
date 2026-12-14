# =============================================================================
# Images/figures_4_5/_figure_common.R -- shared setup for make_figure4.R / make_figure5.R
# -----------------------------------------------------------------------------
# Rebuilds paper Figures 4 and 5 entirely in R, panel by panel, assembled with
# ggpubr::ggarrange(). No PowerPoint step.
#
# Every panel here was traced to Alex's own chunks:
#   Fig 4 A      SG_Paper_FigCode.Rmd, "Figure 11 / A"      (line ~4825)
#   Fig 4 B,C    eCLIPSE_Analysis.Rmd, eCLIPSE_full()       (+ "Image Pannels")
#   Fig 5 A,B    eCLIPSE_Analysis.Rmd, KD_FILES x BINDING_RBPS, plot = TRUE
#   Fig 5 C      eCLIPSE_Analysis.Rmd, "Binding profile similarity"  (line ~3521)
#   Fig 5 D      VerenaAS_script.Rmd,  "RBM39 vs Candidates"         (line ~645)
#
# RUN FROM THE CHARM REPO ROOT:
#     setwd("/path/to/CHARM"); source("Images/figures_4_5/make_figure5.R")
#
# -----------------------------------------------------------------------------
# WHAT YOU MUST PROVIDE, AND WHERE
# -----------------------------------------------------------------------------
# Copy these ten files into   Images/figures_4_5/data_fig4_5/   using the names in the
# left column. Four sources are all called Vulcan_all.txt in different RBP
# folders, so they get an RBP prefix here -- otherwise they would collide.
# Source paths are relative to PROJECTS_ROOT (default ~/Projects).
#
#   data_fig4_5/eCLIPSE_BigExon.csv
#       <- StressGranules/AS.WC_Transcriptome/eCLIPSE/eCLIPSE_BigExon.csv
#          The binding metagenome: 1000 position columns + EVENTS + RBP.
#          Nothing substitutes for it; no map panel works without it.
#   data_fig4_5/RBM39_Vulcan_all.txt
#       <- JesusGil/SplicingPerSe/NEW_VulcanTable_rbm39_prol.txt
#          NOTE: under JesusGil, NOT StressGranules. There is no shRNAExp/RBM39/.
#   data_fig4_5/U2AF1_Vulcan_all.txt
#       <- StressGranules/AS.WC_Transcriptome/shRNAExp/U2AF1/Vulcan_all.txt
#   data_fig4_5/U2AF2_Vulcan_all.txt
#       <- StressGranules/AS.WC_Transcriptome/shRNAExp/U2AF2/Vulcan_all.txt
#   data_fig4_5/TIA1_Vulcan_all.txt
#       <- StressGranules/AS.WC_Transcriptome/shRNAExp/TIA1/Vulcan_all.txt
#   data_fig4_5/YBX3_Vulcan_all.txt
#       <- StressGranules/AS.WC_Transcriptome/shRNAExp/YBX3/Vulcan_all.txt
#   data_fig4_5/AllwSG.txt
#       <- StressGranules/SGPAPER/Protein Stuff/AllwSG.txt
#          (falls back to this repo's example_data/AllwSG.txt if absent)
#   data_fig4_5/AllwoSG.txt
#       <- StressGranules/SGPAPER/Protein Stuff/AllwoSG.txt
#   data_fig4_5/dsRNAExp.txt
#       <- StressGranules/SGPAPER/Protein Stuff/dsRNAExp.txt
#   data_fig4_5/dsRNAExp_wo.txt
#       <- StressGranules/SGPAPER/Protein Stuff/dsRNAExp_wo.txt
#
# You can copy them one at a time: each script calls check_data() first and
# prints, for every file still missing, the exact path to copy it from. A file
# still sitting only at its original location is used from there, so a partly
# filled folder still runs as far as it can.
#
# Figure 5 panel C does NOT use CHARM's data/QS2_Files. It is built from
# eCLIPSE_full(plot = FALSE)$oddsratio_data, i.e. the same binding matrix.
#
# From this repo, nothing to fetch:
#   eCLIPSE/eCLIPSE_plotting_functions.Rmd   (eCLIPSE_full)
#   plot_theme.R                             (theme_charm, fonts, sizes)
#   example_data/AllwSG.txt                  (fallback)
# =============================================================================

PROJECTS_ROOT <- Sys.getenv("CHARM_PROJECTS_ROOT", unset = "~/Projects")

# ---- derived paths ----------------------------------------------------------
PROJECTS_ROOT <- path.expand(PROJECTS_ROOT)
CHARM_ROOT    <- path.expand(getOption("charm.root", getwd()))
DATA_DIR      <- file.path(CHARM_ROOT, "Images", "figures_4_5", "data_fig4_5")
OUT_DIR       <- file.path(CHARM_ROOT, "Images", "figures_4_5", "output")

# Local name in data_fig4_5/  ->  original path, relative to PROJECTS_ROOT.
# This table is the single source of truth for where each file came from; the
# README in data_fig4_5/ is the same list in prose.
DATA_SOURCES <- c(
  "eCLIPSE_BigExon.csv"  = "StressGranules/AS.WC_Transcriptome/eCLIPSE/eCLIPSE_BigExon.csv",
  # Optional. eCLIPSE_Analysis.Rmd substitutes this on top of the base matrix.
  # NOTE: its sibling BigExon_events_hg19_RBM39.txt is deliberately NOT listed --
  # it is a 28-column raw overlap table, not a metagenome, so the notebook line
  # that reads it into eCLIPSE_BigExon_full cannot have produced the figure.
  "eCLIPSE_Ben_SeveralRBPs.rds"   = "StressGranules/AS.WC_Transcriptome/eCLIPSE/eCLIPSE_Ben_SeveralRBPs.rds",
  "RBM39_Vulcan_all.txt" = "JesusGil/SplicingPerSe/NEW_VulcanTable_rbm39_prol.txt",
  "U2AF1_Vulcan_all.txt" = "StressGranules/AS.WC_Transcriptome/shRNAExp/U2AF1/Vulcan_all.txt",
  "U2AF2_Vulcan_all.txt" = "StressGranules/AS.WC_Transcriptome/shRNAExp/U2AF2/Vulcan_all.txt",
  "TIA1_Vulcan_all.txt"  = "StressGranules/AS.WC_Transcriptome/shRNAExp/TIA1/Vulcan_all.txt",
  "YBX3_Vulcan_all.txt"  = "StressGranules/AS.WC_Transcriptome/shRNAExp/YBX3/Vulcan_all.txt",
  "AllwSG.txt"           = "StressGranules/SGPAPER/Protein Stuff/AllwSG.txt",
  "AllwoSG.txt"          = "StressGranules/SGPAPER/Protein Stuff/AllwoSG.txt",
  "dsRNAExp.txt"         = "StressGranules/SGPAPER/Protein Stuff/dsRNAExp.txt",
  "dsRNAExp_wo.txt"      = "StressGranules/SGPAPER/Protein Stuff/dsRNAExp_wo.txt"
)

data_source <- function(name) file.path(PROJECTS_ROOT, DATA_SOURCES[[name]])

# Resolve one input: the copy in data_fig4_5/ wins; otherwise the original
# location is used if it is reachable; otherwise return the data_fig4_5/ path
# so the error names the place the file should be put.
data_file <- function(name) {
  if (!name %in% names(DATA_SOURCES))
    stop("Unknown data file '", name, "'. Known: ",
         paste(names(DATA_SOURCES), collapse = ", "), call. = FALSE)
  here <- file.path(DATA_DIR, name)
  if (file.exists(here)) return(here)
  orig <- data_source(name)
  if (file.exists(orig)) return(orig)
  here
}

# ---- print sizing (A4) ------------------------------------------------------
# Text on paper obeys one rule:
#     printed pt = export pt x (placed width / export width)
# The figures are exported bigger than the page and scaled down into it, so the
# way to get large text is to export at a modest width AND set generous fonts.
# The sizes below are deliberately larger than plot_theme.R's screen defaults.
A4_TEXT_W <- (210 - 40) / 25.4     # A4 portrait minus 20 mm margins = 6.69 in
A4_TEXT_H <- (297 - 40) / 25.4     #                                 = 10.12 in

FIG_SCALE <- 1.0                   # shrink the export further if you want more
FIG_DPI   <- 300

suppressPackageStartupMessages({
  library(ggplot2); library(ggpubr); library(data.table); library(ggrepel)
})
source(file.path(CHARM_ROOT, "plot_theme.R"))

# plot_theme.R sets the screen sizes (12/14/16) and calls theme_set(). Override
# them AFTER sourcing -- theme_charm() reads these globals when it is called,
# so reassigning them here is what actually changes the figures.
CHARM_SIZE_TEXT  <- 14             # tick labels, legends, in-plot text
CHARM_SIZE_AXIS  <- 16             # axis titles
CHARM_SIZE_TITLE <- 18             # panel titles
CHARM_GEOM_TEXT  <- CHARM_SIZE_TEXT / ggplot2::.pt
ggplot2::theme_set(theme_charm())

# ---- helpers ----------------------------------------------------------------

# Load ONLY the function definitions from an .R/.Rmd, ignoring top-level example
# calls in it (those would need data we have not loaded).
load_functions <- function(path, env = globalenv()) {
  if (!file.exists(path)) stop("Not found: ", path, call. = FALSE)
  src <- path
  if (grepl("\\.Rmd$", path, ignore.case = TRUE)) {
    if (!requireNamespace("knitr", quietly = TRUE))
      stop("Package 'knitr' is needed to read ", basename(path), call. = FALSE)
    src <- tempfile(fileext = ".R")
    knitr::purl(path, output = src, quiet = TRUE, documentation = 0L)
  }
  kept <- character(0)
  for (e in parse(src)) {
    if (is.call(e) && length(e) == 3L &&
        as.character(e[[1L]]) %in% c("<-", "=", "<<-") &&
        is.call(e[[3L]]) && identical(as.character(e[[3L]][[1L]]), "function")) {
      eval(e, envir = env); kept <- c(kept, as.character(e[[2L]]))
    }
  }
  message(sprintf("  %-40s -> %s", basename(path), paste(kept, collapse = ", ")))
  invisible(kept)
}

pick_col <- function(df, patterns, what) {
  for (p in patterns) {
    hit <- grep(p, names(df), value = TRUE)
    if (length(hit)) return(hit[1L])
  }
  stop("Could not find the ", what, " column. Columns present: ",
       paste(names(df), collapse = ", "), call. = FALSE)
}

# A splicing table for eCLIPSE_full()'s ASfile: needs Event.ID + dPSI. Kept as a
# data.frame with the ORIGINAL column names, because eCLIPSE_full() indexes
# ASfile$Event.ID and ASfile$dPSI directly.
read_as_table <- function(path) {
  d  <- as.data.frame(data.table::fread(path, header = TRUE))
  id <- pick_col(d, c("^Event\\.?ID$", "^EVENT$", "^event_id$"), "event-ID")
  ps <- pick_col(d, c("^dPSI$", "^deltaPSI$", "^dpsi$"), "dPSI")
  d$Event.ID <- as.character(d[[id]])
  d$dPSI     <- suppressWarnings(as.numeric(d[[ps]]))
  d[!is.na(d$dPSI), , drop = FALSE]
}

# Each RBP's knockdown table, as copied into data_fig4_5/ with an RBP prefix.
shrna_table <- function(rbp) read_as_table(data_file(paste0(rbp, "_Vulcan_all.txt")))

# A limma topTable-style file whose gene names sit in the first column (V1),
# as Alex reads them: row.names(x) <- x$V1; x$V1 <- NULL
# The limma tables (dsRNAExp*.txt) were saved with write.table() and row names:
# the header has 6 names, every data row 7 fields (gene + 6 values). fread()
# misreads that and takes the first gene row as the header; read.table() is
# built for exactly this layout and puts the genes in the row names.
read_expr_table <- function(path) {
  d <- utils::read.table(path, header = TRUE, sep = "", quote = "\"",
                         check.names = FALSE, stringsAsFactors = FALSE)
  if (!any(grepl("^(gene|Gene|symbol|Symbol|V1)$", names(d))) &&
      !identical(rownames(d), as.character(seq_len(nrow(d)))))
    d <- cbind(gene = rownames(d), d, stringsAsFactors = FALSE)
  g <- if ("V1" %in% names(d)) "V1" else
    pick_col(d, c("^gene$", "^Gene$", "^symbol$", "^Symbol$"), "gene-symbol")
  x <- pick_col(d, c("^logFC$", "^log2FoldChange$", "^log2FC$"), "log2 fold-change")
  y <- pick_col(d, c("^B$", "^B\\.stat", "^Bstat", "^lods$"), "B-statistic")
  out <- data.frame(gene  = as.character(d[[g]]),
                    logFC = suppressWarnings(as.numeric(d[[x]])),
                    B     = suppressWarnings(as.numeric(d[[y]])),
                    stringsAsFactors = FALSE)
  out[stats::complete.cases(out), , drop = FALSE]
}

# ---- the binding matrix -----------------------------------------------------
# eCLIPSE_BigExon.csv is ~14 GB of QUOTED text in 1003 columns. Read whole it
# needs tens of GB in R -- it does not crash, it just thrashes, which looks
# exactly like a hang. eCLIPSE_full() only ever uses rows whose EVENTS appear in
# the ASfile (its first line is an %in% against rnamapfile$EVENTS), so keeping
# only those rows is EXACTLY equivalent and leaves ~2.6% of the file: 374 MB on
# disk, ~0.4 GB in R. That filtered copy lives beside the original as
# eCLIPSE_BigExon_subset.csv and is what the scripts read.
BIND_SUBSET <- file.path(DATA_DIR, "eCLIPSE_BigExon_subset.csv")

binding_matrix_path <- function() {
  if (file.exists(BIND_SUBSET)) BIND_SUBSET else data_file("eCLIPSE_BigExon.csv")
}

# Rebuild the filtered copy. `as_tables` is a list of ASfile data.frames (or a
# character vector of event IDs); every event any of them mentions is kept.
# Needs grep on the PATH; one pass over the 14 GB file, a couple of minutes.
# Every splicing table used by Figures 4 and 5. The filtered matrix must be
# built from ALL of them: a map whose events are missing from it comes out with
# bound counts that are too low (the totals stay right, so it is easy to miss).
FIGURE_TABLES <- c("RBM39_Vulcan_all.txt", "U2AF1_Vulcan_all.txt", "U2AF2_Vulcan_all.txt",
                   "TIA1_Vulcan_all.txt", "YBX3_Vulcan_all.txt", "AllwSG.txt", "AllwoSG.txt")
all_figure_tables <- function() lapply(FIGURE_TABLES, function(f) read_as_table(data_file(f)))

build_binding_subset <- function(as_tables,
                                 full = data_file("eCLIPSE_BigExon.csv"),
                                 out  = BIND_SUBSET) {
  if (!file.exists(full))
    stop("Full matrix not found: ", full, call. = FALSE)
  ev <- if (is.character(as_tables)) as_tables
        else unique(unlist(lapply(as_tables, function(d) as.character(d$Event.ID))))
  ev <- unique(ev[!is.na(ev) & nzchar(ev)])
  message("  building ", basename(out), " for ", length(ev), " events (one pass over ",
          round(file.info(full)$size / 1e9, 1), " GB)")
  pat <- tempfile(fileext = ".txt")
  # EVENTS is the second-to-last field, so ,"EVENT"," matches it and nothing else
  writeLines(paste0(',"', ev, '","'), pat)
  hdr <- system2("head", c("-1", shQuote(full)), stdout = TRUE)
  writeLines(hdr, out)
  st <- system(sprintf("LC_ALL=C grep -F -f %s %s >> %s",
                       shQuote(pat), shQuote(full), shQuote(out)))
  if (st > 1) stop("grep failed (status ", st, ") while filtering the matrix.", call. = FALSE)
  message("  wrote ", basename(out), ": ",
          round(file.info(out)$size / 1e6), " MB")
  invisible(out)
}

# Is this object the 1000-position binding metagenome eCLIPSE_full() expects?
# eCLIPSE_full() drops columns 1001:1002 BY POSITION, so anything else silently
# mangles the data rather than erroring.
is_binding_matrix <- function(x) {
  is.data.frame(x) && ncol(x) == 1002 &&
    identical(names(x)[1001:1002], c("EVENTS", "RBP"))
}

read_binding_matrix <- function(path = binding_matrix_path()) {
  sz <- file.info(path)$size
  if (!identical(path, BIND_SUBSET) && !is.na(sz) && sz > 2e9)
    stop("\n", basename(path), " is ", round(sz / 1e9, 1), " GB. Reading it whole will\n",
         "exhaust memory and look like a hang. Build the filtered copy first:\n",
         "    build_binding_subset(all_figure_tables())\n", call. = FALSE)
  message("  reading ", basename(path), " (", round(sz / 1e6), " MB)")
  m <- data.table::fread(path, header = TRUE, drop = 1, data.table = FALSE)
  if (!is_binding_matrix(m))
    stop(basename(path), " is not a binding metagenome: expected 1002 columns with ",
         "EVENTS/RBP at 1001:1002, got ", ncol(m), " columns ending in ",
         paste(utils::tail(names(m), 2), collapse = "/"), ".", call. = FALSE)

  # eCLIPSE_Analysis.Rmd substitutes a second matrix on top of the base. Merge it
  # only if it really is one -- the sibling file BigExon_events_hg19_RBM39.txt is
  # NOT (it is a 28-column raw overlap table, the INPUT to the matrix-building
  # step), so the notebook line that reads it into eCLIPSE_BigExon_full cannot
  # have been in effect when the figure was made. It is ignored here.
  ben_path <- data_file("eCLIPSE_Ben_SeveralRBPs.rds")
  if (file.exists(ben_path)) {
    ben <- try(as.data.frame(readRDS(ben_path)), silent = TRUE)
    if (inherits(ben, "try-error") || !is_binding_matrix(ben)) {
      warning(basename(ben_path), " is not a 1002-column binding matrix -- ignored.",
              call. = FALSE)
    } else {
      ben[, 1:1000] <- lapply(ben[, 1:1000], function(x) as.numeric(as.character(x)))
      drop_rbps <- unique(ben[, "RBP"])
      shared    <- length(intersect(unique(ben$EVENTS), unique(m$EVENTS)))
      before    <- nrow(m)
      m <- m[!m$RBP %in% drop_rbps, ]
      m <- rbind(m, ben)
      message("  merged ", basename(ben_path), ": RBP(s) ",
              paste(drop_rbps, collapse = ", "), "; ", before, " -> ", nrow(m), " rows; ",
              shared, " of its events were already present")
      if (shared == 0)
        warning(basename(ben_path), " shares no events with the base matrix -- its IDs ",
                "look like a different build (hg19 vs hg38). It adds rows but almost ",
                "nothing that your splicing tables can match.", call. = FALSE)
    }
  }

  m$EVENTS <- as.character(m$EVENTS)
  message("    ", nrow(m), " rows x ", ncol(m), " cols, ",
          length(unique(m$RBP)), " RBPs, ", length(unique(m$EVENTS)), " events")
  m
}

check_data <- function(needed) {
  rows <- lapply(needed, function(n) {
    p <- data_file(n)
    # the filtered copy stands in for the full binding matrix
    if (identical(n, "eCLIPSE_BigExon.csv") && file.exists(BIND_SUBSET))
      return(list(name = "eCLIPSE_BigExon_subset.csv", path = BIND_SUBSET,
                  ok = TRUE, local = TRUE))
    list(name = n, path = p, ok = file.exists(p),
         local = identical(p, file.path(DATA_DIR, n)))
  })
  for (r in rows) {
    where <- if (!r$ok) "" else if (r$local) "  (data_fig4_5/)" else "  (original location)"
    message(sprintf("  [%s] %-22s%s", if (r$ok) "ok " else "MISSING", r$name, where))
  }
  miss <- Filter(function(r) !r$ok, rows)
  if (length(miss)) {
    message("\nCopy the missing file(s) into ", DATA_DIR, " :")
    for (r in miss)
      message(sprintf("  cp %-60s %s", shQuote(data_source(r$name)), shQuote(r$path)))
    stop("\n", length(miss), " input file(s) missing -- see the copy commands above.",
         call. = FALSE)
  }
  invisible(TRUE)
}

save_figure <- function(plot, file, width, height) {
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  out <- file.path(OUT_DIR, file)
  ggplot2::ggsave(out, plot, width = width * FIG_SCALE, height = height * FIG_SCALE,
                  dpi = FIG_DPI, bg = "white", limitsize = FALSE)
  message(sprintf("\nSaved %s  (%.0f x %.0f px)", out,
                  width * FIG_SCALE * FIG_DPI, height * FIG_SCALE * FIG_DPI))
  invisible(out)
}

# eCLIPSE_full() hardcodes its own text at 15 pt, and builds the
# Increased/Maintained/Decreased row by putting all three labels at the SAME x
# and pushing them apart with hjust = -0.75 / 0.5 / 1.75. That makes the row
# 3.5 label-widths wide, so its total width grows with the FONT and spills off
# the panel -- which is why the row crops however the figure is sized.
#
# The fix is positional, not a font guess: pin the three labels to x = 0, 0.5, 1
# of a 0..1 axis with hjust = 0, 0.5, 1, so they are always inside the panel.
# Cropping then cannot happen; the only limit is each label staying under a
# third of the panel width, which 4.6 does comfortably.
#
# Done by rewriting the loaded copy of the function, so Alex's file is untouched.
retune_map_text <- function(label_size = 4.6, text_size = 15, env = globalenv()) {
  if (!exists("eCLIPSE_full", envir = env)) stop("Load eCLIPSE_full() first.", call. = FALSE)
  src <- paste(deparse(get("eCLIPSE_full", envir = env)), collapse = "\n")
  n0  <- nchar(src)

  # 1. give the label row a real 0..1 x axis (anchored just before theme_void)
  src <- sub('hjust = 1.75) + theme_void()',
             paste0('hjust = 1.75) + ggplot2::scale_x_continuous(limits = c(0, 1), ',
                    'expand = ggplot2::expansion(mult = 0.02)) + theme_void()'),
             src, fixed = TRUE)
  # 2. centre the three labels at 1/6, 1/2 and 5/6 of the width
  src <- sub('x = 1(, y = 0,\\s*label = paste0\\("Unchanged: )', 'x = 0.5\\1',  src)
  src <- sub('x = 1(, y = 0,\\s*label = paste0\\("Decreased: )',  'x = 0.17\\1', src)
  src <- sub('x = 1(, y = 0,\\s*label = paste0\\("Increased: )',  'x = 0.83\\1', src)
  # 3. each label centred on its own x instead of the original spread
  src <- sub('(paste0\\("Increased: (?s).*?)hjust = -0.75', '\\1hjust = 0.5', src, perl = TRUE)
  src <- sub('(paste0\\("Decreased: (?s).*?)hjust = 1.75',  '\\1hjust = 0.5', src, perl = TRUE)
  # 4. two lines per label ("Decreased" over "191 (659)"): on one line the
  #    three labels are wider than the map and run into each other
  for (w in c("Increased", "Unchanged", "Decreased"))
    src <- sub(paste0('"', w, ': "'), paste0('"', w, '\\n"'), src, fixed = TRUE)
  src <- gsub('")\\n")', '")")', src, fixed = TRUE)
  #    ...and a taller label row to hold them. The density plot (top) also
  #    carries the title, so it gets more height than the chi-squared plot to
  #    end up with a plotting area of about the same size.
  src <- gsub("heights = c(0.4, 0.1, 0.4)", "heights = c(0.46, 0.2, 0.42)", src, fixed = TRUE)
  # 4b. density plot: drop the empty x-axis title (x = "" still reserves a
  #     line) and use ~3 y ticks so the labels are not packed together
  src <- sub('x = "",', 'x = NULL,', src, fixed = TRUE)
  src <- sub('scale_color_manual(values = c(IncreasedEvents = "#de425b",',
             'scale_y_continuous(n.breaks = 3) + scale_color_manual(values = c(IncreasedEvents = "#de425b",',
             src, fixed = TRUE)
  # 5. sizes
  src <- gsub("size = 4.5", paste0("size = ", label_size), src, fixed = TRUE)
  src <- gsub("size = 15",  paste0("size = ", text_size),  src, fixed = TRUE)

  ok <- c(axis    = grepl("scale_x_continuous(limits = c(0, 1)", src, fixed = TRUE),
          mid     = grepl('x = 0.5, y = 0', src, fixed = TRUE),
          left    = grepl('x = 0.17, y = 0', src, fixed = TRUE),
          right   = grepl('x = 0.83, y = 0', src, fixed = TRUE),
          size    = grepl(paste0("size = ", label_size), src, fixed = TRUE),
          twoline = grepl('"Unchanged\\n"', src, fixed = TRUE),
          height  = grepl("heights = c(0.46, 0.2, 0.42)", src, fixed = TRUE),
          ybreaks = grepl("scale_y_continuous(n.breaks = 3)", src, fixed = TRUE))
  if (!all(ok))
    warning("retune_map_text(): could not rewrite ",
            paste(names(ok)[!ok], collapse = ", "),
            " -- eCLIPSE_full() may have changed. Labels may still crop.", call. = FALSE)
  assign("eCLIPSE_full", eval(parse(text = src)), envir = env)
  message("  map labels on two lines, centred at 1/6, 1/2, 5/6, size ", label_size,
          "; map text ", text_size, " pt")
  invisible(ok)
}

# What the figure will look like once it is placed on an A4 page.
report_print_size <- function(file, w, h) {
  sc <- min(A4_TEXT_W / w, A4_TEXT_H / h)
  message(sprintf("  %s: %.1f x %.1f in -> fills %.2f x %.2f in of the page",
                  file, w, h, w * sc, h * sc))
  message(sprintf("    printed text: maps %.1f pt | ticks %.1f pt | axis titles %.1f pt",
                  15 * sc, CHARM_SIZE_TEXT * sc, CHARM_SIZE_AXIS * sc))
}

# The repo copy of eCLIPSE_full() (Version 0.93) first keeps only splicing events
# that are present in the binding matrix. The published Figure 5 was made with
# Alex's earlier version, which kept every VastDB exon event ("HsaEX...") instead.
# That changes the totals in brackets and every proportion in the maps and in
# panel C. This puts the earlier filter back, in this R session only; the Rmd is
# not modified. Only valid for VastDB IDs, as in Figures 4 and 5.
use_published_event_filter <- function(env = globalenv()) {
  if (!exists("eCLIPSE_full", envir = env)) stop("Load eCLIPSE_full() first.", call. = FALSE)
  src <- paste(deparse(get("eCLIPSE_full", envir = env)), collapse = "\n")
  # deparse() may break this line after the comma, hence \\s* before "]"
  old <- "ASfile\\[ASfile\\$Event\\.ID %in% rnamapfile\\$EVENTS,\\s*\\]"
  if (!grepl(old, src, perl = TRUE)) {
    warning("use_published_event_filter(): filter line not found -- ",
            "eCLIPSE_full() may have changed. Counts may not match the paper.", call. = FALSE)
    return(invisible(FALSE))
  }
  src <- sub(old, 'ASfile[grepl("HsaEX", ASfile$Event.ID), ]', src, perl = TRUE)
  assign("eCLIPSE_full", eval(parse(text = src)), envir = env)
  invisible(TRUE)
}

# One RNA-binding-map column: density track + event counts + chi-squared track.
binding_map_panel <- function(bind, as_tab, rnaBP, title, psi = 0.05) {
  p <- eCLIPSE_full(rnamapfile = bind, ASfile = as_tab, rnaBP = rnaBP,
                    metric = "EffectSize", pvalthreshold = 0.05,
                    PSIthreshold = psi, plot = TRUE, title = title)
  if (is.null(p)) stop("eCLIPSE_full() returned nothing for ", rnaBP, " / ", title,
                       " -- too few events.", call. = FALSE)
  p
}

message("figure_common.R loaded. CHARM_ROOT=", CHARM_ROOT,
        " | PROJECTS_ROOT=", PROJECTS_ROOT)
