# Reproducing the article

These scripts reproduce every table, figure and number quoted in the article
on fitting and choosing shared low-rank bases from transmitted second moments,
with an application to heartbeat compression. They use exported functions of
`beatpool`, base R, `ggplot2` and `MASS`; step 6 also calls the package's
internal matrix exponential.

```r
Sys.setenv(BP_DATA = "data", BP_OUT = "article-output", BP_CORES = "4")
source(system.file("article", "run_all.R", package = "beatpool"))
```

| Step | Script | Output in `BP_OUT` |
|---|---|---|
| 1 | `01_data.R` | downloads the MIT-BIH Arrhythmia, MIT-BIH Supraventricular Arrhythmia and St Petersburg INCART databases from PhysioNet, the 49 industry portfolios of the Kenneth R. French data library and the FRED recession indicator; writes `beats_*.rds` and `corpora.csv` |
| 2 | `02_heldout.R` | held-out errors, rate-distortion grid, basis choice and the normal-versus-ventricular task (`<corpus>_*.csv`) |
| 2b | `05_choose_C.R` | exploratory: number of shared bases chosen at the receiver by `cv_shared()` within each held-out fold (`<corpus>_cvheld.csv`, `_cvfold.csv`, `_cvall.csv`); about 80 minutes with 4 cores |
| 3 | `03_summary.R` | paired bootstrap intervals (`rules.csv`), means, rates, LaTeX tables and `values.tex` |
| 4 | `04_figures.R` | the figures of the article (PDF) |
| 6 | `06_simulation.R` | Monte Carlo study with known groups of records (`sim_reps.csv`, `sim_summary.csv`, `values_sim.tex`, `tab_sim.tex`); about two hours with 4 cores, and `BP_SIM_REUSE=1` rebuilds the summary, values and table from the stored replicates |
| 7 | `07_lowcomplexity.R` | exploratory: multiplication-free versions of the shared bases, with the scale chosen by the receiver (`lowcomplexity.csv`, `values_lc.tex`, `tab_lowcomplexity.tex`); a few minutes |

`values.tex`, `values_sim.tex` and `values_lc.tex` define, through
`\bpval{key}{text}`, every number quoted in the text of the article, so that the manuscript reads them instead of copying them.

The PhysioNet databases are fixed releases (version 1.0.0). The French data
library revises its returns from time to time, so a fresh download may change
the financial results in the third decimal place; the article used the file
downloaded in October 2026.
