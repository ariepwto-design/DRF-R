# Unduh 35 data regresi OpenML-CTR23 (suite 353; Fischer dkk. 2023) di RStudio
# Jalankan di komputer yang terhubung internet, lalu salin folder CTR23 ke server: ~/3-DRF/DATA/CTR23
VERSI <- "2026-12-03a"
SUITE <- 353
KELUAR <- file.path(getwd(), "CTR23")
dir.create(KELUAR, showWarnings = FALSE)

pakai_mlr3oml <- requireNamespace("mlr3oml", quietly = TRUE)
if (!pakai_mlr3oml) {
  message("Paket mlr3oml tidak ada; memakai API OpenML langsung (jsonlite + foreign).")
  if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite")
}

API <- "https://www.openml.org/api/v1/json/"
ambil_json <- function(url) jsonlite::fromJSON(url, simplifyVector = FALSE)

daftar_tugas <- function() {
  if (pakai_mlr3oml) return(mlr3oml::ocl(SUITE)$task_ids)
  unlist(ambil_json(paste0(API, "study/", SUITE))$study$tasks$task_id)
}

ambil_tugas <- function(tid) {
  if (pakai_mlr3oml) {
    tk <- mlr3oml::otsk(tid)
    d <- as.data.frame(tk$data$data)
    return(list(nama = tk$data$name, task_id = tid, data_id = tk$data_id,
                x = d[, tk$feature_names, drop = FALSE], y = as.numeric(d[[tk$target_names]])))
  }
  inp <- ambil_json(paste0(API, "task/", tid))$task$input
  sumber <- Filter(function(i) i$name == "source_data", inp)[[1]]$data_set
  did <- as.integer(sumber$data_set_id); target <- sumber$target_feature
  des <- ambil_json(paste0(API, "data/", did))$data_set_description
  tmp <- tempfile(fileext = ".arff")
  download.file(des$url, tmp, mode = "wb", quiet = TRUE)
  d <- foreign::read.arff(tmp)
  buang <- c(target, unlist(des$ignore_attribute), unlist(des$row_id_attribute))
  list(nama = des$name, task_id = tid, data_id = did,
       x = d[, setdiff(names(d), buang), drop = FALSE], y = as.numeric(d[[target]]))
}

tugas <- daftar_tugas()
cat(sprintf("Suite %d: %d tugas\n", SUITE, length(tugas)))
ringkas <- list()
for (tid in tugas) {
  b <- list.files(KELUAR, pattern = sprintf("^t%d_", tid), full.names = TRUE)
  res <- if (length(b)) readRDS(b[1]) else tryCatch(ambil_tugas(tid), error = function(e) e)
  if (inherits(res, "error")) { cat(sprintf("GAGAL tugas %d: %s\n", tid, conditionMessage(res))); next }
  if (!length(b)) saveRDS(res, file.path(KELUAR, sprintf("t%d_%s.rds", tid, gsub("[^A-Za-z0-9]+", "_", res$nama))))
  kat <- sum(!vapply(res$x, is.numeric, TRUE))
  ringkas[[length(ringkas) + 1]] <- data.frame(task_id = tid, data_id = res$data_id, nama = res$nama,
                                               n = length(res$y), p = ncol(res$x), kategorik = kat,
                                               hilang_x = sum(is.na(res$x)), hilang_y = sum(is.na(res$y)))
  cat(sprintf("%-6d %-35s n = %6d  p = %3d\n", tid, res$nama, length(res$y), ncol(res$x)))
}
ringkas <- do.call(rbind, ringkas)
write.csv(ringkas, file.path(KELUAR, "daftar_CTR23.csv"), row.names = FALSE)
cat(sprintf("\nTersimpan %d dari %d data di %s\n", nrow(ringkas), length(tugas), KELUAR))
