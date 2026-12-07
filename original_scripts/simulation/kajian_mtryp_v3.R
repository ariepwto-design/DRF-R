# Tambahan simulasi v3: RF dan DRF-R dengan mtry = p (nodesize 5, 50 ulangan) untuk memisahkan pengaruh mtry dari ET
# Data, lipatan, dan seed sama dengan kajian_DRF_regresi_v3.R sehingga berpasangan dengan RF dan DRF-R
VERSI_ET <- "2026-12-03m"
if (!exists("WORKER_ET")) WORKER_ET <- FALSE
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           OMP_THREAD_LIMIT = "1", R_RANGER_NUM_THREADS = "1")
SEBAGAI_WORKER <- TRUE
source(file.path(Sys.getenv("DRF_BASIS", unset = path.expand("~/3-DRF")), "KODE", "kajian_DRF_regresi_v3.R"))
SKRIP_ET <- file.path(BASIS, "KODE", "kajian_mtryp_v3.R")
DIR_ET <- file.path(HASIL_DIR, "mc_mtryp")
R_SUB <- 50
METODE_P <- c(RF_p = NA, DRF_a000_p = 0, DRF_a010_p = 0.1)
if (!exists("N_INTI_ET")) N_INTI_ET <- 20

satu_ulangan_ET <- function(kd, r) {
  kond <- DATA_K[kd, ]
  set.seed(SEED + 1e5 * kd + r)
  d <- bangkit(kond$N, kond$fungsi, kond$snr)
  s2 <- VAR_F[[kond$fungsi]] / kond$snr
  idx <- sample(kond$N)
  lipat <- list(idx[seq_len(kond$N / 2)], idx[-seq_len(kond$N / 2)])
  n_lat <- kond$N / 2
  hasil <- list(); pred0 <- list()
  ns <- 5
  for (a in 1:2) {
    lat <- lipat[[a]]; uji <- lipat[[3 - a]]
    for (m in names(METODE_P)) {
      t0 <- Sys.time()
      set.seed(SEED + 2e7 + 1e5 * kd + 10 * r + a)
      fit <- if (m == "RF_p") randomForest(d$x[lat, ], d$y[lat], ntree = NTREE, mtry = P, nodesize = ns) else {
        setel_ambang(METODE_P[[m]]); DRF.default(d$x[lat, ], d$y[lat], ntree = NTREE, mtry = P, nodesize = ns) }
      detik <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      u <- ukur_hutan(fit, d$x[lat, ], d$y[lat], d$x[uji, ], d$f[uji], s2)
      hasil[[length(hasil) + 1]] <- data.frame(kond, nodesize = "ns5", nodesize_n = ns, n_latih = n_lat,
                                               r = r, arah = a, metode = m, t(u), detik = detik, check.names = FALSE)
    }
  }
  list(ukuran = do.call(rbind, hasil))
}

berkas_ET <- function(kd, r) file.path(DIR_ET, sprintf("d%02d_r%03d.rds", kd, r))
kerjakan_ET <- function(j, tugas) {
  kd <- tugas$kd[j]; r <- tugas$r[j]
  if (file.exists(berkas_ET(kd, r))) return(NULL)
  res <- tryCatch(satu_ulangan_ET(kd, r), error = function(e) e)
  if (inherits(res, "error")) return(sprintf("GAGAL d%02d r%03d: %s", kd, r, conditionMessage(res)))
  saveRDS(res, berkas_ET(kd, r))
  sprintf("d%02d r%03d selesai", kd, r)
}

if (!WORKER_ET) {
  cat("== kajian_ETp_v3 versi", VERSI_ET, "==\n")
  dir.create(DIR_ET, showWarnings = FALSE, recursive = TRUE)
  muat_drf(DRF_DIR, DRF_LIB)
  tugas <- expand.grid(r = seq_len(R_SUB), kd = seq_len(nrow(DATA_K)))
  tugas <- tugas[order(-DATA_K$N[tugas$kd], tugas$kd, tugas$r), ]
  tugas <- tugas[!file.exists(berkas_ET(tugas$kd, tugas$r)), ]
  cat(sprintf("Tugas: %d; belum selesai: %d\n", nrow(DATA_K) * R_SUB, nrow(tugas)))
  if (nrow(tugas)) {
    t_mulai <- Sys.time()
    cl <- parallel::makeCluster(N_INTI_ET)
    parallel::clusterCall(cl, function(p) { assign("WORKER_ET", TRUE, envir = globalenv()); source(p); muat_drf(DRF_DIR, DRF_LIB); NULL }, SKRIP_ET)
    log <- tryCatch(parallel::parLapplyLB(cl, seq_len(nrow(tugas)), kerjakan_ET, tugas = tugas),
                    finally = parallel::stopCluster(cl))
    gagal <- grep("^GAGAL", unlist(log), value = TRUE)
    if (length(gagal)) writeLines(gagal, file.path(HASIL_DIR, "gagal_mtryp.txt"))
    cat(sprintf("Selesai dalam %.2f jam; gagal: %d\n",
                as.numeric(difftime(Sys.time(), t_mulai, units = "hours")), length(gagal)))
  }

  # Ringkasan: rasio terhadap RF (mtry 3) dan RF_p, berpasangan pada ulangan 1..R_SUB
  HE <- do.call(rbind, lapply(list.files(DIR_ET, pattern = "\\.rds$", full.names = TRUE), function(b) readRDS(b)$ukuran))
  HR <- do.call(rbind, lapply(list.files(DIR_MC, pattern = "\\.rds$", full.names = TRUE), function(b) {
    u <- readRDS(b)$ukuran; u[u$nodesize == "ns5" & u$r <= R_SUB & u$metode %in% c("RF", "DRF_a000", "DRF_a010"), ] }))
  fe <- list.files(file.path(HASIL_DIR, "mc_ETp"), pattern = "\\.rds$", full.names = TRUE)
  HT <- do.call(rbind, lapply(fe, function(b) { u <- readRDS(b)$ukuran; u[u$nodesize == "ns5" & u$r <= R_SUB, ] }))
  H <- rbind(HE, HR[, names(HE)], HT[, names(HE)])
  per_r <- aggregate(cbind(MSE_f = MSE_B200, daun, detik) ~ fungsi + N + snr + r + metode, data = H, FUN = mean)
  write.csv(per_r, file.path(HASIL_DIR, "per_ulangan_mtryp.csv"), row.names = FALSE)
  w <- reshape(per_r[, c("fungsi", "N", "snr", "r", "metode", "MSE_f")], idvar = c("fungsi", "N", "snr", "r"),
               timevar = "metode", direction = "wide")
  names(w) <- sub("MSE_f.", "", names(w), fixed = TRUE)
  options(width = 200)
  for (pb in c("RF", "RF_p", "ET_p")) {
    cat(sprintf("\n== Rataan rasio MSE_f terhadap %s menurut fungsi x SNR (nodesize 5, %d ulangan) ==\n", pb, R_SUB))
    for (m in setdiff(c("RF_p", "DRF_a000_p", "DRF_a010_p", "DRF_a000", "DRF_a010", "ET_p"), pb)) {
      w$q <- w[[m]] / w[[pb]]
      cat("--", m, "\n"); print(round(tapply(w$q, w[, c("fungsi", "snr")], mean), 3))
    }
  }
  cat("\n== Rasio menurut N x SNR terhadap ET_p ==\n")
  for (m in c("RF_p", "DRF_a000_p", "DRF_a010_p")) { w$q <- w[[m]] / w$ET_p; cat("--", m, "\n"); print(round(tapply(w$q, w[, c("N", "snr")], mean), 3)) }
  cat("\nSelesai. Keluaran di", HASIL_DIR, "\n")
}
