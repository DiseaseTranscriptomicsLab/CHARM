# Figures 4 and 5: data and how to reproduce them

Scripts (in `Images/figures_4_5/`, run from the CHARM repo root):

```r
source("Images/figures_4_5/make_figure4.R")   # -> Images/figures_4_5/output/Figure4.png
source("Images/figures_4_5/make_figure5.R")   # -> Images/figures_4_5/output/Figure5.png
```

Both use `Images/figures_4_5/_figure_common.R` (shared setup) and Alex's
`eCLIPSE_full()` from `eCLIPSE/eCLIPSE_plotting_functions.Rmd`. R packages:
data.table, ggplot2, ggpubr, ggrepel, knitr.

With the files and settings below, the scripts reproduce **every event count
printed in the published figures** (36 in Figure 4 A/B/C maps, 36 in Figure 5
A/B maps, with the V3 settings) and **all 30 correlations in Figure 5C**. This was checked number by
number on 11 Dec 2026.

## Input files

Put each file in this folder (`Images/figures_4_5/data_fig4_5/`) under the name in the
first column. Paths in the second column are relative to the projects root:
`~/Projects` by default, or the `CHARM_PROJECTS_ROOT` environment variable. On
the server that is `/mnt/scratch/home/alexandre/Projects`.

| Put here as | Copy from | Used by |
|---|---|---|
| `eCLIPSE_BigExon.csv` | `StressGranules/AS.WC_Transcriptome/eCLIPSE/eCLIPSE_BigExon.csv` | Fig 4 B,C · Fig 5 A,B,C (only to build the filtered copy, see below) |
| `RBM39_Vulcan_all.txt` | `JesusGil/SplicingPerSe/NEW_VulcanTable_rbm39_prol.txt` | Fig 5 A,B,C,D |
| `U2AF1_Vulcan_all.txt` | `StressGranules/AS.WC_Transcriptome/shRNAExp/U2AF1/Vulcan_all.txt` | Fig 5 A,B,C,D |
| `U2AF2_Vulcan_all.txt` | `StressGranules/AS.WC_Transcriptome/shRNAExp/U2AF2/Vulcan_all.txt` | Fig 5 A,B,C,D |
| `TIA1_Vulcan_all.txt` | `StressGranules/AS.WC_Transcriptome/shRNAExp/TIA1/Vulcan_all.txt` | Fig 4 B |
| `YBX3_Vulcan_all.txt` | `StressGranules/AS.WC_Transcriptome/shRNAExp/YBX3/Vulcan_all.txt` | Fig 4 C |
| `AllwSG.txt` | `StressGranules/SGPAPER/Protein Stuff/AllwSG.txt` | Fig 4 B,C |
| `AllwoSG.txt` | `StressGranules/SGPAPER/Protein Stuff/AllwoSG.txt` | Fig 4 B,C |
| `dsRNAExp.txt` | `StressGranules/SGPAPER/Protein Stuff/dsRNAExp.txt` | Fig 4 A (SG competent) |
| `dsRNAExp_wo.txt` | `StressGranules/SGPAPER/Protein Stuff/dsRNAExp_wo.txt` | Fig 4 A (SG incompetent) |
| `eCLIPSE_Ben_SeveralRBPs.rds` *(optional)* | `StressGranules/AS.WC_Transcriptome/eCLIPSE/eCLIPSE_Ben_SeveralRBPs.rds` | merged into the binding matrix if present; does not change any published number |

Things that are easy to get wrong:

- **TIA1, not TIAL1.** `shRNAExp/TIA1/` and `shRNAExp/TIAL1/` sit side by side
  and both contain a `Vulcan_all.txt`. The TIAL1 table gives the wrong counts in
  Figure 4B (shRNA column). Check: at dPSI 0.1 the TIA1 table has
  166 / 1938 / 403 decreased / maintained / increased exon events.
  (`shRNAExp/TIA1/TIA1_VulcanTable_both.txt` gives the same counts.)
- **RBM39 comes from JesusGil**, not StressGranules: there is no
  `shRNAExp/RBM39/` folder.
- Four sources are all called `Vulcan_all.txt`, hence the RBP prefix here.
- `dsRNAExp*.txt` were saved with `write.table()` and row names (6 column names,
  7 fields per row). The scripts read them with `read.table()`; `fread()` would
  take the first gene as the header.
- `AllwSG.txt` also exists in this repo at `example_data/AllwSG.txt`; the
  scripts fall back to it if there is no copy here.

The scripts look in this folder first, then at the original path.
`check_data()` prints the exact copy command for every file still missing.

These files are data, not code: they are gitignored (see `.gitignore` here).

## Settings that reproduce the published figures

These are set in the scripts; they are listed here because the figures cannot be
reproduced without them.

| | Setting | Where |
|---|---|---|
| Event filter (both figures) | Alex's **original** filter: keep every VastDB exon event (`HsaEX…`) | `use_published_event_filter()` |
| Fig 4 B, C | dPSI **0.1** for all six maps | `PSI_THRESH` in `make_figure4.R` |
| Fig 5 A, B | dPSI **0.1** for all three knockdowns (the published V3 figure had RBM39 at 0.05; see the note in `make_figure5.R`) | `PSI_THRESH` in `make_figure5.R` |
| Fig 5 C | dPSI **0.1** for all three knockdowns | `PSI_THRESH_C` in `make_figure5.R` |

**Why the event filter matters.** The repo copy of `eCLIPSE_full()` (commit
"Version 0.93", Sept 2026) starts by keeping only events that are present in the
binding matrix. The published figures were made with the earlier version, which
keeps every `HsaEX` event. The new filter changes the totals in brackets and
every proportion (maps and Fig 5C). `use_published_event_filter()` restores the
original line for the R session only; the Rmd is not modified.

**Thresholds vs. the legends.** Since Dec 2026 every map and panel uses dPSI
0.1, as both legends state. The V3 figure had the RBM39 row of Figure 5A/B at
0.05, so the counts in that row differ from V3.

## The filtered binding matrix: eCLIPSE_BigExon_subset.csv

`eCLIPSE_BigExon.csv` is ~14 GB of quoted text in 1003 columns. Read whole it
needs tens of GB in R: it does not error, it thrashes, which looks like a hang.
`eCLIPSE_full()` only uses rows whose `EVENTS` appear in the splicing tables, so
a copy with only those rows gives identical results. That copy is
`eCLIPSE_BigExon_subset.csv` (290 MB, 72,299 rows, 2,721 events). The scripts
use it automatically and fall back to the full file only if it is absent.

**It must be built from all seven splicing tables.** A map whose events are
missing from it comes out with bound counts that are too low, while the totals
in brackets stay right, so the error is easy to miss. If you replace or add a
table, rebuild it (one pass over the 14 GB file, about 95 s):

```r
source("Images/figures_4_5/_figure_common.R")
build_binding_subset(all_figure_tables())
```

`all_figure_tables()` reads every file in `FIGURE_TABLES` (`_figure_common.R`).
Once the subset is built, the 14 GB original is no longer needed here.

## Other files in this folder

Not used by the scripts; safe to remove:

- `BigExon_events_hg19_RBM39.txt`: a 28-column raw overlap table (input to the
  matrix-building step), not a binding matrix. `eCLIPSE_Analysis.Rmd` has a line
  that reads it into the matrix, but it cannot have been used for the figures.
- `SplicingPerSe/`: copied in while searching for the right RBM39 table.
- `_to_delete/`: the previous filtered matrix (built from the TIAL1 table by
  mistake) and an empty scratch file.
