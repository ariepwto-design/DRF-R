# DRF-R: Double Random Forest for Regression

Code, results, and a complete reproducible pipeline for the article

> Purwanto, A., Wijayanto, H., Susetyo, B., and Erfiani. *Double Random Forest for Regression*. Submitted to *Communications in Statistics – Simulation and Computation*.

DRF-R extends double random forest (Han, Kim, and Lee 2020) to regression. Each tree is grown on all training cases.
At every node with at least `tau * n` cases, the split is searched on a bootstrap sample of the node's cases and then
applied to the original cases. The threshold `tau` is a tuning parameter:

| `tau` | Behaviour |
|---|---|
| `0` | bootstrap at every node |
| `0.1` | rule of Han et al. (2020), the default |
| `> 1` | no bootstrap at all (random forest without the tree-level bootstrap, RF-NB) |

This page is a standard operating procedure (SOP): Part A shows how to use DRF-R on your own data,
Part B how to reproduce every table and figure of the article.

---

## Part A. Using DRF-R

### A1. Requirements

- R 4.x with the packages `randomForest` and `ranger` (`ranger` only for the comparison method ET).
- A C and Fortran compiler for `R CMD SHLIB`. Linux servers and RStudio Server usually have one; on Windows install Rtools; on macOS the Xcode command-line tools and gfortran.

### A2. Put the code on the R server

Either clone the repository in a terminal:

```
git clone https://github.com/ariepwto-design/DRF-R.git ~/DRF-R
```

or, without git, download the ZIP (green **Code** button → **Download ZIP**), then in RStudio Server use
**Files → Upload** to upload the ZIP (RStudio unpacks it). Rename the folder to `DRF-R` if needed.

### A3. Compile and load (once per R session)

```r
setwd("~/DRF-R")
install.packages(c("randomForest", "ranger"))   # only if not yet installed
source("R/drf_r.R")
drf_build()          # compiles src/ into build/drfr/DRFR.so and loads it (a few seconds)
```

In later sessions the library can be loaded without compiling: `source("R/drf_r.R"); drf_load()`.

### A4. Fit and predict

```r
# x: numeric matrix of predictors, y: numeric response
set.seed(1)
x <- matrix(runif(1000 * 5), 1000, 5, dimnames = list(NULL, paste0("X", 1:5)))
y <- 10 * sin(pi * x[, 1] * x[, 2]) + 5 * x[, 3] + rnorm(1000)
train <- 1:800

fit  <- drf(x[train, ], y[train], tau = 0.1, ntree = 500, nodesize = 5)
yhat <- predict(fit, x[-train, ])
mean((y[-train] - yhat)^2)             # test error
```

`drf()` returns an object of class `randomForest`, so `predict()`, `getTree()`, and `treesize()` of the
randomForest package can be used on it.

Notes:

- **Predictors must be numeric.** Convert factors to dummy variables first, e.g. `model.matrix(~ . - 1, data)`.
- **Missing values are not allowed.** Impute them first (e.g. the median of the training data).
- **There is no out-of-bag error.** Every tree contains every training case (`fit$oob.times` is 0), so the
  out-of-bag error printed by `print(fit)` is not meaningful. Use a test set or cross-validation (A6).
- **Reproducibility:** call `set.seed()` before `drf()`.
- `tau` is stored in the compiled library. `drf()` sets it on every call; when calling `DRF.default()` directly,
  set it first with `drf_set_tau()` (check with `drf_get_tau()`).

### A5. Choosing `tau`, `nodesize`, and `mtry`

Recommendations from the simulation (54 data conditions) and the benchmark (35 datasets) of the article:

1. Use **deep trees**: `nodesize = 5` or about 2% of the training data. This is also the best nodesize for RF in almost all conditions.
2. **`tau = 0.1`** is the default and gave the best balance on real data (better than RF on 18 of 35 datasets, worse on 3 noisy ones).
3. For **very noisy, large data** (for example an R² of RF below 0.5), use **`tau = 0`**: in the simulation with nodesize 5 it was significantly better than RF in 47 of 54 conditions and never significantly worse.
4. Do **not** combine `tau <= 0.1` with shallow trees (`nodesize` of 10% of the training data or more).
5. Keep **`mtry < p`** when `tau > 0` (the default is `floor(p / 3)`); with `mtry = p` the trees become nearly identical. When only a few predictors are relevant, a larger `mtry` can help, so choose `mtry` together with `tau`.
6. When the relationship is expected to be smooth and the data are few, also try Extra-Trees with `mtry = p` as a comparison.

### A6. Tuning by cross-validation

```r
cv_drf <- function(x, y, grid, K = 5, ntree = 300, seed = 1) {
  set.seed(seed)
  fold <- sample(rep_len(1:K, nrow(x)))
  grid$cv_mse <- sapply(seq_len(nrow(grid)), function(g) mean(sapply(1:K, function(k) {
    tr <- fold != k
    set.seed(seed + k)
    fit <- drf(x[tr, ], y[tr], tau = grid$tau[g], nodesize = grid$nodesize[g], ntree = ntree)
    mean((y[!tr] - predict(fit, x[!tr, ]))^2)
  })))
  grid[order(grid$cv_mse), ]
}
grid <- expand.grid(tau = c(0, 0.05, 0.1, 0.2), nodesize = c(5, ceiling(0.02 * 800)))
res  <- cv_drf(x[train, ], y[train], grid)
res
best <- res[1, ]
fit  <- drf(x[train, ], y[train], tau = best$tau, nodesize = best$nodesize, ntree = 500)
```

### A7. Saving a fitted model

A fitted forest is an ordinary R object: `saveRDS(fit, "fit.rds")`, later `fit <- readRDS("fit.rds")`.
Prediction needs only the randomForest package; the DRF-R library is needed for fitting.

### A8. Functions in `R/drf_r.R`

| Function | Purpose |
|---|---|
| `drf_build(src, out_dir, lib)` | Compile the C/Fortran code in `src/` and load it |
| `drf_load(path)` | Load an already compiled library |
| `drf_set_tau(tau)`, `drf_get_tau()` | Set or read the threshold `tau` |
| `drf(x, y, tau, ntree, mtry, nodesize, ...)` | Fit a DRF-R forest |
| `DRF.default(x, y, ..., dll)` | Low-level fitting function (copy of `FuncDRF.R` of Han et al. 2020); `dll` selects the compiled library |

---

## Part B. Reproducing the article

### B1. One document, from compilation to the last figure

`DRF-R_pipeline.Rmd` runs the whole study on the R server and produces one HTML report:

1. compiles three libraries: DRF-R, DRF-R with the old fixed threshold, and the unchanged DRF code of Han et al.;
2. runs the three verification stages of Table 2 live;
3. runs one simulation replication step by step and checks that it reproduces the stored results;
4. computes Tables 3–9, A1, A2 and Figures 1–3, S1, S2 from the per-replication results;
5. runs one benchmark fold (when the CTR23 data are present) and computes Table 10 and Figure 4;
6. saves all tables (CSV, and Excel if `openxlsx` is installed) and figures (PNG, 300 dpi) in `output/`, with the session information and MD5 checksums.

**RStudio Server:** open `DRF-R_pipeline.Rmd` → **Knit → Knit to HTML** (about 10–15 minutes).

**Terminal** (from the repository folder):

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript -e 'rmarkdown::render("DRF-R_pipeline.Rmd")'
```

If `Rscript` reports that pandoc is missing, use the copy bundled with RStudio Server: in the RStudio console run
`Sys.getenv("RSTUDIO_PANDOC")`, then in the terminal `export RSTUDIO_PANDOC=<that path>` before `Rscript`.

### B2. Full re-run of the simulation and the benchmark

By default the full simulation (5,400 tasks) and benchmark (875 tasks) are read from `results/`. To re-run them
from scratch, set the parameters (one task file per task in `output/`, so an interrupted run resumes):

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nohup Rscript -e 'rmarkdown::render("DRF-R_pipeline.Rmd",
  params = list(full_simulation = TRUE, full_benchmark = TRUE, cores = 20))' > pipeline.log 2>&1 &
ls output/simulation/mc | wc -l     # simulation progress (target 5400)
ls output/benchmark/cv | wc -l      # benchmark progress (target 875)
```

| Parameter | Default | Meaning |
|---|---|---|
| `full_simulation` | `false` | re-run the 5,400 simulation tasks (about 12 hours on 20 cores) |
| `full_benchmark` | `false` | re-run the 875 benchmark tasks (about 3 hours on 20 cores; needs the data) |
| `cores` | `20` | parallel worker processes, one thread each |
| `data_dir` | `data/CTR23` | folder with the CTR23 `.rds` files |
| `out_dir` | `output` | output folder |

**Benchmark data.** OpenML is often blocked on campus networks. Run `benchmark/download_CTR23.R` on a computer
with internet access, then upload the resulting `CTR23` folder to `data/CTR23` in the repository.

Seeds: 2026 (verification and simulation) and 2027 (benchmark). The results may differ slightly with other
versions of R, randomForest, or ranger; the versions used are listed in the report.

### B3. Where each result comes from

| Article | Section of the report | Input |
|---|---|---|
| Table 2 | 3 Verification | computed live |
| Tables 3, 4, A1, Figure 1 | 5.2 Ratio to RF | `results/simulation/per_replication*.csv.gz` |
| Tables 5, 6 | 5.3 Oracle | `results/simulation/per_replication*.csv.gz` |
| Table 7, Figure 2 | 5.4 Bias and variance | `results/simulation/bias_variance*.csv` |
| Table 8, Figures 3, S1, S2 | 5.5 Number of trees | `results/simulation/per_replication*.csv.gz` |
| Table 9 | 5.6 ANOVA | `results/simulation/per_replication_part*.csv.gz` |
| Table A2 | 5.8 mtry = p | `results/simulation/per_replication_mtryp.csv.gz` |
| Table 10, Figure 4 | 6 Benchmark | `results/benchmark/per_fold.csv.gz` |

---

## Repository structure

| Path | Content |
|---|---|
| `DRF-R_pipeline.Rmd` | Complete pipeline (Part B) |
| `R/drf_r.R` | R interface (Part A) |
| `src/` | C and Fortran source. `regrf_drf.c` (no tree-level bootstrap) and `regTree_drf.c` (node-level bootstrap with threshold `tau`) are our changes; the other files are the DRF code of Han et al. (2020), unchanged |
| `src/han_original/` | `regrf.c` and `regTree.c` of Han et al. (2020), unchanged; used only for verification |
| `src/legacy/` | DRF-R before `tau` became a parameter (fixed threshold 0.1); used only for verification |
| `results/` | Per-replication simulation results and per-fold benchmark results |
| `benchmark/download_CTR23.R` | Download of the 35 OpenML-CTR23 datasets |
| `figures/` | Figures of the article |
| `original_scripts/` | Scripts and outputs exactly as run on the server (Indonesian comments and column names), kept for provenance |

### Method and variable codes

| Code | Meaning |
|---|---|
| `RF`, `RF_TB`, `RF_SS` | RF; RF-NB (RF without tree-level bootstrap); RF with 63.2% subsampling (benchmark only) |
| `DRF_a000`, `DRF_a005`, `DRF_a010`, `DRF_a020` | DRF-R with `tau` = 0, 0.05, 0.1, 0.2 |
| `ET`, `ET_p` | Extra-Trees with `mtry = 3` and `mtry = p` in the simulation; in the benchmark `ET` uses `mtry = p` |
| `RF_p`, `DRF_a000_p`, `DRF_a010_p` | runs with `mtry = p` (Table A2) |
| `nodesize`: `ns5`, `ns2`, `ns5p`, `ns10` | nodesize 5 cases, 2%, 5%, 10% of the training size |
| `MSE_f`, `MSE_B1` … `MSE_B200` | error against the true function with 200 trees, and with the first `B` trees |
| `var_tree`, `rho_tree` | between-tree variance and between-tree error correlation |
| `setel_ambang_drf`, `baca_ambang_drf`, `drf_ambang` | C names for "set threshold", "read threshold", "threshold" |

### Provenance

The files in `results/` are the outputs of the server runs reported in the article; only the column names and the
function labels (`tangga` → `step`, `campuran` → `mixed`) were translated to English, the numbers are unchanged.
The original files are in `original_scripts/server_outputs/`, except `per_ulangan.csv.gz` (17.7 MB, MD5 `ed3695e3f19d31520ac2b1bc2a45ce6b`), whose content is `results/simulation/per_replication_part1–3.csv.gz` split into three parts to stay within the upload limit. In `src/`, only the comments of the two DRF-R files
were translated; the code is identical to the version used for the article.

## License

GPL-3.0. The C and Fortran code is derived from the `randomForest` package (Breiman, Cutler, Liaw, and Wiener; GPL ≥ 2)
through the DRF code of Han, Kim, and Lee (2020).

## References

- Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5–32.
- Fischer, S. F., Harutyunyan, L., Feurer, M., and Bischl, B. (2023). OpenML-CTR23 – A curated tabular regression benchmarking suite. *AutoML Conference 2023 (Workshop)*.
- Geurts, P., Ernst, D., and Wehenkel, L. (2006). Extremely randomized trees. *Machine Learning*, 63(1), 3–42.
- Han, S., Kim, H., and Lee, Y.-S. (2020). Double random forest. *Machine Learning*, 109(8), 1569–1586. https://doi.org/10.1007/s10994-020-05889-1
- Liaw, A., and Wiener, M. (2002). Classification and regression by randomForest. *R News*, 2(3), 18–22.
