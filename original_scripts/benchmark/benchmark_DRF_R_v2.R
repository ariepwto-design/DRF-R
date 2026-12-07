# Benchmark DRF-R pada 35 data regresi OpenML-CTR23 (RF_SS: subsampel 63,2% tanpa pemulihan; ET: mtry = p sesuai Geurts dkk. 2006): validasi silang 5-fold x 5 ulangan; uji t terkoreksi, Wilcoxon + Holm, Friedman
VERSI <- "2026-12-03c"
cat("== benchmark_DRF_R versi", VERSI, "==\n")
if (!exists("SEBAGAI_WORKER")) SEBAGAI_WORKER <- FALSE
if (!exists("ANALISIS_SAJA")) ANALISIS_SAJA <- FALSE
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           OMP_THREAD_LIMIT = "1", R_RANGER_NUM_THREADS = "1")
options(ranger.num.threads = 1)

# Code 1. Pengaturan
BASIS <- Sys.getenv("DRF_BASIS", unset = if (.Platform$OS.type == "windows") "D:/USULAN PROPOSAL DISERTASI 25/DISERTASI/3-DRF" else
  path.expand("~/3-DRF"))
SKRIP_PATH <- file.path(BASIS, "KODE", "benchmark_DRF_R_v2.R")
DATA_DIR   <- file.path(BASIS, "DATA", "CTR23")
HASIL_DIR  <- file.path(BASIS, "HASIL", "CTR23_v3")
DRF_DIR    <- file.path(BASIS, "DRF3")
DRF_LIB    <- "DRFreg3.so"

if (!exists("N_INTI")) N_INTI <- if (.Platform$OS.type == "windows") 3 else 20
NTREE    <- 200
NODESIZE <- 5
K_CV     <- 5
R_CV     <- 5
N_MAKS   <- 10000
LEVEL_OH <- 10
SEED     <- 2027
METODE <- c("RF", "RF_SS", "RF_TB", "ET", "DRF_a000", "DRF_a005", "DRF_a010", "DRF_a020")
AMBANG <- c(DRF_a000 = 0, DRF_a005 = 0.05, DRF_a010 = 0.10, DRF_a020 = 0.20)

suppressPackageStartupMessages({ library(randomForest); library(ranger) })
source(file.path(BASIS, "KODE", "DRF_regresi.R"))
setel_ambang <- function(a) invisible(.C("setel_ambang_drf", as.double(a), PACKAGE = DRF_DLL))

# Code 2. Penyiapan data: kategorik <= 10 taraf jadi dummy, selebihnya kode bilangan bulat
siapkan_data <- function(b) {
  d <- readRDS(b)
  ok <- is.finite(d$y)
  x <- d$x[ok, , drop = FALSE]; y <- d$y[ok]
  x[] <- lapply(x, function(v) if (is.logical(v) || is.character(v)) factor(v) else v)
  kol <- list()
  for (nm in names(x)) {
    v <- x[[nm]]
    if (is.factor(v)) {
      v <- droplevels(v)
      if (anyNA(v)) v <- factor(ifelse(is.na(v), "(hilang)", as.character(v)))
      if (nlevels(v) < 2) next
      if (nlevels(v) <= LEVEL_OH) {
        m <- sapply(levels(v)[-1], function(l) as.numeric(v == l))
        if (!is.matrix(m)) m <- matrix(m, ncol = nlevels(v) - 1)
        colnames(m) <- make.names(paste(nm, levels(v)[-1], sep = "_"))
        kol[[nm]] <- m
      } else kol[[nm]] <- matrix(as.numeric(v), dimnames = list(NULL, make.names(nm)))
    } else kol[[nm]] <- matrix(as.numeric(v), dimnames = list(NULL, make.names(nm)))
  }
  x <- do.call(cbind, kol)
  colnames(x) <- make.unique(colnames(x))
  x <- x[, apply(x, 2, function(v) length(unique(v[!is.na(v)])) > 1), drop = FALSE]
  n_asli <- length(y)
  set.seed(SEED + d$task_id)
  if (n_asli > N_MAKS) { i <- sort(sample(n_asli, N_MAKS)); x <- x[i, , drop = FALSE]; y <- y[i] }
  list(nama = d$nama, task_id = d$task_id, x = x, y = y, n_asli = n_asli)
}

isi_hilang <- function(x_lat, x_uji) {
  med <- apply(x_lat, 2, median, na.rm = TRUE)
  for (j in which(colSums(is.na(x_lat)) > 0 | colSums(is.na(x_uji)) > 0)) {
    x_lat[is.na(x_lat[, j]), j] <- med[j]; x_uji[is.na(x_uji[, j]), j] <- med[j]
  }
  list(x_lat, x_uji)
}

# Code 3. Pendugaan
latih_hutan <- function(metode, x, y, seed) {
  mtry <- max(floor(ncol(x) / 3), 1)
  set.seed(seed)
  if (metode == "RF") return(randomForest(x, y, ntree = NTREE, mtry = mtry, nodesize = NODESIZE))
  if (metode == "RF_SS") return(randomForest(x, y, ntree = NTREE, mtry = mtry, nodesize = NODESIZE,
                                             replace = FALSE, sampsize = ceiling(0.632 * nrow(x))))
  if (metode == "RF_TB") return(randomForest(x, y, ntree = NTREE, mtry = mtry, nodesize = NODESIZE,
                                             replace = FALSE, sampsize = nrow(x)))
  if (metode == "ET") return(ranger(x = as.data.frame(x), y = y, num.trees = NTREE, mtry = ncol(x),
                                    min.node.size = NODESIZE, splitrule = "extratrees", num.random.splits = 1,
                                    replace = FALSE, sample.fraction = 1, num.threads = 1, seed = seed))
  setel_ambang(AMBANG[[metode]])
  DRF.default(x, y, ntree = NTREE, mtry = mtry, nodesize = NODESIZE)
}
prediksi <- function(fit, x) if (inherits(fit, "ranger"))
  predict(fit, data = as.data.frame(x), num.threads = 1)$predictions else predict(fit, x)

# Code 4. Satu tugas = satu data x satu ulangan x satu lipatan
DIR_CV <- file.path(HASIL_DIR, "cv")
nama_berkas <- function(tid, r, k) file.path(DIR_CV, sprintf("t%d_r%d_k%d.rds", tid, r, k))

satu_lipatan <- function(berkas, r, k) {
  d <- siapkan_data(berkas)
  set.seed(SEED + 1000 * r + d$task_id)
  lip <- sample(rep_len(seq_len(K_CV), length(d$y)))
  uji <- which(lip == k); lat <- which(lip != k)
  xx <- isi_hilang(d$x[lat, , drop = FALSE], d$x[uji, , drop = FALSE])
  hasil <- lapply(METODE, function(m) {
    t0 <- Sys.time()
    fit <- latih_hutan(m, xx[[1]], d$y[lat], SEED + 1e5 * r + 1e3 * k + d$task_id)
    detik <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    pr <- prediksi(fit, xx[[2]])
    data.frame(task_id = d$task_id, nama = d$nama, n = length(d$y), n_asli = d$n_asli, p = ncol(d$x),
               r = r, k = k, n_latih = length(lat), n_uji = length(uji), metode = m,
               MSE = mean((d$y[uji] - pr)^2), R2 = 1 - mean((d$y[uji] - pr)^2) / mean((d$y[uji] - mean(d$y[uji]))^2),
               detik = detik)
  })
  do.call(rbind, hasil)
}

kerjakan <- function(j, tugas) {
  if (file.exists(nama_berkas(tugas$tid[j], tugas$r[j], tugas$k[j]))) return(NULL)
  res <- tryCatch(satu_lipatan(tugas$berkas[j], tugas$r[j], tugas$k[j]), error = function(e) e)
  if (inherits(res, "error")) return(sprintf("GAGAL t%d r%d k%d: %s", tugas$tid[j], tugas$r[j], tugas$k[j], conditionMessage(res)))
  saveRDS(res, nama_berkas(tugas$tid[j], tugas$r[j], tugas$k[j]))
  sprintf("t%d r%d k%d selesai", tugas$tid[j], tugas$r[j], tugas$k[j])
}

# Code 5. Menjalankan (paralel, melanjutkan yang belum selesai)
if (!SEBAGAI_WORKER && !ANALISIS_SAJA) {
  if (!file.exists(file.path(DRF_DIR, "src", DRF_LIB))) stop("Jalankan kajian_DRF_regresi_v3.R lebih dulu agar ", DRF_LIB, " terbentuk dan teruji.")
  muat_drf(DRF_DIR, DRF_LIB)
  berkas <- list.files(DATA_DIR, pattern = "^t[0-9]+_.*\\.rds$", full.names = TRUE)
  if (!length(berkas)) stop("Data CTR23 tidak ada di ", DATA_DIR)
  tid <- as.integer(sub("^t([0-9]+)_.*", "\\1", basename(berkas)))
  info <- do.call(rbind, lapply(berkas, function(b) { d <- siapkan_data(b)
    data.frame(task_id = d$task_id, nama = d$nama, n_asli = d$n_asli, n = length(d$y), p = ncol(d$x)) }))
  print(info, row.names = FALSE)
  dir.create(DIR_CV, showWarnings = FALSE, recursive = TRUE)
  write.csv(info, file.path(HASIL_DIR, "info_data.csv"), row.names = FALSE)
  tugas <- expand.grid(k = seq_len(K_CV), r = seq_len(R_CV), i = seq_along(berkas))
  tugas$berkas <- berkas[tugas$i]; tugas$tid <- tid[tugas$i]
  tugas <- tugas[order(-(info$n * info$p)[match(tugas$tid, info$task_id)]), ]
  tugas <- tugas[!file.exists(nama_berkas(tugas$tid, tugas$r, tugas$k)), ]
  cat(sprintf("Tugas: %d; belum selesai: %d\n", length(berkas) * K_CV * R_CV, nrow(tugas)))
  if (nrow(tugas)) {
    t_mulai <- Sys.time()
    cl <- parallel::makeCluster(N_INTI)
    parallel::clusterCall(cl, function(p) {
      assign("SEBAGAI_WORKER", TRUE, envir = globalenv()); source(p); muat_drf(DRF_DIR, DRF_LIB); NULL
    }, SKRIP_PATH)
    log <- tryCatch(parallel::parLapplyLB(cl, seq_len(nrow(tugas)), kerjakan, tugas = tugas),
                    finally = parallel::stopCluster(cl))
    gagal <- grep("^GAGAL", unlist(log), value = TRUE)
    if (length(gagal)) writeLines(gagal, file.path(HASIL_DIR, "gagal.txt"))
    cat(sprintf("Selesai dalam %.1f jam; gagal: %d\n",
                as.numeric(difftime(Sys.time(), t_mulai, units = "hours")), length(gagal)))
  }
}

# Code 6. Analisis
if (!SEBAGAI_WORKER) {
  H <- do.call(rbind, lapply(list.files(DIR_CV, pattern = "\\.rds$", full.names = TRUE), readRDS))
  lengkap <- names(which(table(H$task_id) == K_CV * R_CV * length(METODE)))
  H <- H[H$task_id %in% lengkap, ]
  cat(sprintf("\nData lengkap: %d\n", length(lengkap)))
  write.csv(H, file.path(HASIL_DIR, "per_lipatan.csv"), row.names = FALSE)

  # Per data: rataan MSE dan uji t terkoreksi Nadeau-Bengio (2003) terhadap RF
  J <- K_CV * R_CV; rho <- 1 / (K_CV - 1)
  per_data <- do.call(rbind, lapply(split(H, H$task_id), function(d) {
    rf <- d[d$metode == "RF", ]; rf <- rf[order(rf$r, rf$k), ]
    do.call(rbind, lapply(METODE, function(m) {
      e <- d[d$metode == m, ]; e <- e[order(e$r, e$k), ]
      selisih <- e$MSE - rf$MSE
      t <- if (m == "RF" || var(selisih) == 0) NA else mean(selisih) / sqrt((1 / J + rho) * var(selisih))
      data.frame(task_id = d$task_id[1], nama = d$nama[1], n = d$n[1], p = d$p[1], metode = m,
                 MSE = mean(e$MSE), R2 = mean(e$R2), detik = mean(e$detik),
                 rasio = mean(e$MSE) / mean(rf$MSE),
                 p_nb = if (is.na(t)) NA else 2 * pt(-abs(t), J - 1))
    }))
  }))
  per_data$status <- with(per_data, ifelse(is.na(p_nb) | p_nb >= 0.05, "seri", ifelse(rasio < 1, "menang", "kalah")))
  write.csv(per_data, file.path(HASIL_DIR, "per_data.csv"), row.names = FALSE)

  # Lintas data: rataan geometrik rasio, menang/seri/kalah, Wilcoxon + Holm
  lain <- setdiff(METODE, "RF")
  lintas <- do.call(rbind, lapply(lain, function(m) {
    d <- per_data[per_data$metode == m, ]
    data.frame(metode = m, rasio_geom = exp(mean(log(d$rasio))), median_rasio = median(d$rasio),
               menang = sum(d$status == "menang"), seri = sum(d$status == "seri"), kalah = sum(d$status == "kalah"),
               p_wilcoxon = wilcox.test(log(d$rasio), mu = 0, exact = FALSE)$p.value)
  }))
  lintas$p_holm <- p.adjust(lintas$p_wilcoxon, "holm")
  write.csv(lintas, file.path(HASIL_DIR, "lintas_data.csv"), row.names = FALSE)

  # Friedman dan peringkat rataan sebagai uji global; pasca-hoc memakai Wilcoxon + Holm terhadap RF
  # (Benavoli dkk. 2016: uji berbasis peringkat rataan bergantung pada himpunan metode)
  M <- as.matrix(unclass(xtabs(MSE ~ task_id + metode, per_data)))[, METODE]
  rr <- colMeans(t(apply(M, 1, rank)))
  fr <- friedman.test(M)
  peringkat <- data.frame(metode = METODE, peringkat_rataan = rr)
  peringkat <- peringkat[order(peringkat$peringkat_rataan), ]
  write.csv(peringkat, file.path(HASIL_DIR, "peringkat_friedman.csv"), row.names = FALSE)

  # Grafik rasio MSE terhadap RF per data (sumbu log), warna menurut uji t terkoreksi
  png(file.path(HASIL_DIR, "rasio_per_data.png"), width = 2400, height = 1500, res = 300)
  par(mar = c(4, 11, 1, 1))
  lain_g <- setdiff(METODE, "RF")
  g <- per_data[per_data$metode %in% lain_g, ]
  set.seed(1); g$m <- match(g$metode, lain_g) + runif(nrow(g), -0.25, 0.25)
  warna <- c(menang = "#1b7837", seri = "grey60", kalah = "#c51b7d")
  plot(g$rasio, g$m, log = "x", yaxt = "n", pch = 19, cex = 0.7, col = warna[g$status],
       xlab = "Rasio MSE terhadap RF (skala log)", ylab = "")
  axis(2, at = seq_along(lain_g), labels = lain_g, las = 1)
  abline(v = 1, lty = 2)
  points(tapply(g$rasio, g$metode, function(v) exp(mean(log(v))))[lain_g], seq_along(lain_g), pch = 4, cex = 1.6, lwd = 2)
  legend("topright", c(names(warna), "rataan geometrik"), col = c(warna, "black"), pch = c(19, 19, 19, 4), cex = 0.7, bty = "n")
  dev.off()

  options(width = 200)
  cat("\n== Rasio MSE terhadap RF per data (DRF_a010, RF_TB, ET) ==\n")
  w <- reshape(per_data[per_data$metode %in% c("DRF_a010", "RF_TB", "ET"), c("nama", "n", "p", "metode", "rasio")],
               idvar = c("nama", "n", "p"), timevar = "metode", direction = "wide")
  print(w[order(w$n), ], digits = 3, row.names = FALSE)
  cat("\n== Ringkasan lintas data terhadap RF ==\n"); print(lintas, digits = 3, row.names = FALSE)
  cat(sprintf("\n== Friedman: chi2 = %.2f, db = %d, p = %.3g ==\n", fr$statistic, fr$parameter, fr$p.value))
  print(peringkat, digits = 3, row.names = FALSE)
  cat("\n== Median waktu latih satu hutan (detik) ==\n")
  print(round(tapply(per_data$detik, per_data$metode, median), 2))
  cat("\nSelesai. Keluaran di", HASIL_DIR, "\n")
}
