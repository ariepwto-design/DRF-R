# Download the 35 regression datasets of OpenML-CTR23 (suite 353; Fischer et al. 2023).
# Run on a computer with internet access:  Rscript download_CTR23.R
# Output: folder CTR23/ with one file t<task_id>_<name>.rds per dataset (list: x, y, nama, task_id, data_id).
# Copy the folder to the server as <repository>/data/CTR23 (or set data_dir when rendering the pipeline).
# Uses mlr3oml when installed; otherwise the OpenML REST API (jsonlite + foreign).
# The list element names `nama` (name) and `task_id` are kept as in the files used for the article.

SUITE <- 353
OUT <- file.path(getwd(), "CTR23")
dir.create(OUT, showWarnings = FALSE)

use_mlr3oml <- requireNamespace("mlr3oml", quietly = TRUE)
if (!use_mlr3oml) {
  message("mlr3oml not installed; using the OpenML API directly (jsonlite + foreign).")
  if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite")
}

API <- "https://www.openml.org/api/v1/json/"
get_json <- function(url) jsonlite::fromJSON(url, simplifyVector = FALSE)

task_ids <- function() {
  if (use_mlr3oml) return(mlr3oml::ocl(SUITE)$task_ids)
  unlist(get_json(paste0(API, "study/", SUITE))$study$tasks$task_id)
}

get_task <- function(tid) {
  if (use_mlr3oml) {
    tk <- mlr3oml::otsk(tid)
    d <- as.data.frame(tk$data$data)
    return(list(nama = tk$data$name, task_id = tid, data_id = tk$data_id,
                x = d[, tk$feature_names, drop = FALSE], y = as.numeric(d[[tk$target_names]])))
  }
  inp <- get_json(paste0(API, "task/", tid))$task$input
  src <- Filter(function(i) i$name == "source_data", inp)[[1]]$data_set
  did <- as.integer(src$data_set_id); target <- src$target_feature
  des <- get_json(paste0(API, "data/", did))$data_set_description
  tmp <- tempfile(fileext = ".arff")
  download.file(des$url, tmp, mode = "wb", quiet = TRUE)
  d <- foreign::read.arff(tmp)
  drop <- c(target, unlist(des$ignore_attribute), unlist(des$row_id_attribute))
  list(nama = des$name, task_id = tid, data_id = did,
       x = d[, setdiff(names(d), drop), drop = FALSE], y = as.numeric(d[[target]]))
}

ids <- task_ids()
cat(sprintf("Suite %d: %d tasks\n", SUITE, length(ids)))
info <- list()
for (tid in ids) {
  f <- list.files(OUT, pattern = sprintf("^t%d_", tid), full.names = TRUE)
  res <- if (length(f)) readRDS(f[1]) else tryCatch(get_task(tid), error = function(e) e)
  if (inherits(res, "error")) { cat(sprintf("FAILED task %d: %s\n", tid, conditionMessage(res))); next }
  if (!length(f)) saveRDS(res, file.path(OUT, sprintf("t%d_%s.rds", tid, gsub("[^A-Za-z0-9]+", "_", res$nama))))
  info[[length(info) + 1]] <- data.frame(task_id = tid, data_id = res$data_id, name = res$nama,
                                         n = length(res$y), p = ncol(res$x),
                                         categorical = sum(!vapply(res$x, is.numeric, TRUE)),
                                         missing_x = sum(is.na(res$x)), missing_y = sum(is.na(res$y)))
  cat(sprintf("%-6d %-35s n = %6d  p = %3d\n", tid, res$nama, length(res$y), ncol(res$x)))
}
info <- do.call(rbind, info)
write.csv(info, file.path(OUT, "CTR23_list.csv"), row.names = FALSE)
cat(sprintf("\nSaved %d of %d datasets in %s\n", nrow(info), length(ids), OUT))
