# Original scripts (provenance)

These files are kept exactly as they were run on the R server for the article; their comments and column names are
in Indonesian. They are not needed to use or reproduce DRF-R: use `R/drf_r.R` and `DRF-R_pipeline.Rmd` instead.

| File | Role |
|---|---|
| `DRF_regresi.R` | Earlier R interface (replaced by `R/drf_r.R`) |
| `verification/verifikasi_DRF.R` | Verification, Table 2 |
| `verification/Kajian1_DRF-R.Rmd` | Earlier report in Indonesian (replaced by `DRF-R_pipeline.Rmd`) |
| `simulation/kajian_DRF_regresi_v3.R` | Main simulation |
| `simulation/kajian_ETp_v3.R` | Extra-Trees with `mtry = p` |
| `simulation/kajian_mtryp_v3.R` | Supplement with `mtry = p` (Table A2) |
| `benchmark/benchmark_DRF_R_v2.R` | Benchmark on OpenML-CTR23 |
| `benchmark/unduh_CTR23.R`, `unduh_CTR23_api.R` | Data download (replaced by `benchmark/download_CTR23.R`) |
| `server_outputs/` | Result files written by these scripts. `simulation/per_ulangan.csv.gz` (MD5 `ed3695e3f19d31520ac2b1bc2a45ce6b`) is not included because of its size; the same data are in `results/simulation/per_replication_part1–3.csv.gz` with English column names |

Main Indonesian terms: `fungsi` function (`tangga` step, `campuran` mixed); `metode` method; `ambang` threshold;
`ulangan` replication; `lipatan` fold; `n_latih` training size; `ragam` variance; `ragam_pohon` between-tree
variance; `rasio` ratio; `daun` terminal nodes; `detik` seconds; `kemiringan` slope; status `lebih kecil` / `tidak
berbeda` / `lebih besar` = smaller / not different / larger; `menang` / `seri` / `kalah` = win / tie / loss.
