# Tambahan simulasi v3: Extra-Trees dengan mtry = p (anjuran Geurts dkk. 2006 untuk regresi)
# Data, lipatan, dan seed sama dengan kajian_DRF_regresi_v3.R sehingga berpasangan dengan RF dan DRF-R
VERSI_ET <- "2026-12-03a"
if (!exists("WORKER_ET")) WORKER_ET <- FALSE
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           OMP_THREAD_LIMIT = "1", R_RANGER_NUM_THREADS = "1")
SEBAGAI_WORKER <- TRUE
source(file.path(Sys.getenv("DRF_BASIS", unset = path.expand("~/3-DRF")), "KODE", "kajian_DRF_regresi_v3.R"))
SKRIP_ET <- file.path(BASIS, "KODE", "kajian_ETp_v3.R")
DIR_ET <- file.path(HASIL_DIR, "mc_ETp")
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
  for (nm in names(NODESIZE)) {
    ns <- if (NODESIZE[[nm]] == 0) 5 else max(5, ceiling(NODESIZE[[nm]] * n_lat))
    for (a in 1:2) {
      lat <- lipat[[a]]; uji <- lipat[[3 - a]]
      t0 <- Sys.time()
      fit <- ranger(x = as.data.frame(d$x[lat, ]), y = d$y[lat], num.trees = NTREE, mtry = P,
                    min.node.size = ns, splitrule = "extratrees", num.random.splits = 1,
                    replace = FALSE, sample.fraction = 1, num.threads = 1,
                    seed = SEED + 2e7 + 1e5 * kd + 10 * r + a)
      detik <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      u <- ukur_hutan(fit, d$x[lat, ], d$y[lat], d$x[uji, ], d$f[uji], s2)
      hasil[[length(hasil) + 1]] <- data.frame(kond, nodesize = nm, nodesize_n = ns, n_latih = n_lat,
                                               r = r, arah = a, metode = "ET_p", t(u), detik = detik,
                                               check.names = FALSE)
      if (a == 1) pred0[[paste(nm, "ET_p", sep = "|")]] <- as.numeric(prediksi(fit, X0))
    }
  }
  list(ukuran = do.call(rbind, hasil), pred0 = pred0)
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
  tugas <- expand.grid(r = seq_len(R_ULANG), kd = seq_len(nrow(DATA_K)))
  tugas <- tugas[order(-DATA_K$N[tugas$kd], tugas$kd, tugas$r), ]
  tugas <- tugas[!file.exists(berkas_ET(tugas$kd, tugas$r)), ]
  cat(sprintf("Tugas: %d; belum selesai: %d\n", nrow(DATA_K) * R_ULANG, nrow(tugas)))
  if (nrow(tugas)) {
    t_mulai <- Sys.time()
    cl <- parallel::makeCluster(N_INTI_ET)
    parallel::clusterCall(cl, function(p) { assign("WORKER_ET", TRUE, envir = globalenv()); source(p); NULL }, SKRIP_ET)
    log <- tryCatch(parallel::parLapplyLB(cl, seq_len(nrow(tugas)), kerjakan_ET, tugas = tugas),
                    finally = parallel::stopCluster(cl))
    gagal <- grep("^GAGAL", unlist(log), value = TRUE)
    if (length(gagal)) writeLines(gagal, file.path(HASIL_DIR, "gagal_ETp.txt"))
    cat(sprintf("Selesai dalam %.2f jam; gagal: %d\n",
                as.numeric(difftime(Sys.time(), t_mulai, units = "hours")), length(gagal)))
  }

  # Ringkasan ET_p berpasangan dengan RF dan DRF-R (ambang 0,1) dari simulasi utama
  fe <- list.files(DIR_ET, pattern = "\\.rds$", full.names = TRUE)
  E <- lapply(fe, readRDS)
  HE <- do.call(rbind, lapply(E, `[[`, "ukuran"))
  HR <- do.call(rbind, lapply(list.files(DIR_MC, pattern = "\\.rds$", full.names = TRUE), function(b) {
    u <- readRDS(b)$ukuran; u[u$metode %in% c("RF", "ET", "DRF_a010"), ] }))
  H <- rbind(HE, HR[, names(HE)])
  ukuran <- c(paste0("MSE_B", B_GRID), "MSE_pohon", "rho_pohon", "ragam_pohon", "rasio_latih", "daun", "detik")
  kunci <- c(FAKTOR, "nodesize_n", "n_latih", "r", "metode")
  per_r <- aggregate(H[, ukuran], by = H[, kunci], FUN = mean)
  per_r$MSE_f <- per_r$MSE_B200
  write.csv(per_r[per_r$metode == "ET_p", ], file.path(HASIL_DIR, "per_ulangan_ETp.csv"), row.names = FALSE)

  rf <- per_r[per_r$metode == "RF", c(FAKTOR, "r", "MSE_f")]
  pas <- merge(per_r[per_r$metode != "RF", c(FAKTOR, "r", "metode", "MSE_f")], rf, by = c(FAKTOR, "r"), suffixes = c("", "_RF"))
  pas$rasio <- pas$MSE_f / pas$MSE_f_RF
  rasio <- do.call(rbind, lapply(split(pas, pas[, c(FAKTOR, "metode")], drop = TRUE), function(d)
    data.frame(d[1, c(FAKTOR, "metode")], rasio = mean(d$rasio), MCSE = sd(d$rasio) / sqrt(nrow(d)),
               p_wilcoxon = wilcox.test(d$MSE_f, d$MSE_f_RF, paired = TRUE, exact = FALSE)$p.value)))
  rasio$p_holm <- ave(rasio$p_wilcoxon, rasio$metode, FUN = function(p) p.adjust(p, "holm"))
  rasio$status <- with(rasio, ifelse(p_holm >= 0.05, "tidak berbeda", ifelse(rasio < 1, "lebih kecil", "lebih besar")))
  rownames(rasio) <- NULL
  write.csv(rasio[rasio$metode == "ET_p", ], file.path(HASIL_DIR, "rasio_ETp_terhadap_RF.csv"), row.names = FALSE)

  ora <- do.call(rbind, lapply(split(per_r, per_r[, c("fungsi", "N", "snr", "r", "metode")], drop = TRUE), function(d)
    data.frame(d[1, c("fungsi", "N", "snr", "r", "metode")], MSE_oracle = min(d$MSE_f),
               nodesize_oracle = d$nodesize[which.min(d$MSE_f)])))
  ora_p <- merge(ora[ora$metode != "RF", ], ora[ora$metode == "RF", c("fungsi", "N", "snr", "r", "MSE_oracle")],
                 by = c("fungsi", "N", "snr", "r"), suffixes = c("", "_RF"))
  ora_p$rasio <- ora_p$MSE_oracle / ora_p$MSE_oracle_RF
  write.csv(ora[ora$metode == "ET_p", ], file.path(HASIL_DIR, "oracle_ETp.csv"), row.names = FALSE)

  kd_r <- do.call(rbind, lapply(basename(fe), function(b) as.integer(regmatches(b, gregexpr("[0-9]+", b))[[1]])))
  bv <- list()
  for (kd in seq_len(nrow(DATA_K))) {
    pf <- which(kd_r[, 1] == kd)
    if (length(pf) < 2) next
    f0 <- F0[, DATA_K$fungsi[kd]]
    for (key in names(E[[pf[1]]]$pred0)) {
      Pm <- sapply(E[pf], function(s) s$pred0[[key]]); mu <- rowMeans(Pm)
      bv[[length(bv) + 1]] <- data.frame(DATA_K[kd, ], nodesize = strsplit(key, "\\|")[[1]][1], metode = "ET_p",
                                         R = ncol(Pm), bias2 = mean((mu - f0)^2), ragam = mean(apply(Pm, 1, var)),
                                         MSE0 = mean((Pm - f0)^2))
    }
  }
  bv <- do.call(rbind, bv)
  write.csv(bv, file.path(HASIL_DIR, "bias_ragam_ETp.csv"), row.names = FALSE)

  kolom_B <- paste0("MSE_B", B_GRID)
  kurva <- aggregate(per_r[per_r$metode == "ET_p", c(kolom_B, "ragam_pohon", "rho_pohon")],
                     by = per_r[per_r$metode == "ET_p", FAKTOR], FUN = mean)
  teori <- do.call(rbind, lapply(seq_len(nrow(kurva)), function(i) {
    emp <- unlist(kurva[i, kolom_B]) - kurva$MSE_B200[i]
    teo <- kurva$ragam_pohon[i] * (1 / B_GRID - 1 / NTREE); s <- B_GRID < NTREE
    data.frame(kurva[i, c(FAKTOR, "ragam_pohon", "rho_pohon")], kemiringan = unname(coef(lm(emp[s] ~ 0 + teo[s]))))
  }))
  write.csv(teori, file.path(HASIL_DIR, "hbb_ETp.csv"), row.names = FALSE)

  options(width = 200)
  ns_lab <- factor(rasio$nodesize, names(NODESIZE))
  cat("\n== Rataan rasio MSE_f terhadap RF menurut metode x nodesize (ET = mtry 3, ET_p = mtry p) ==\n")
  print(round(tapply(rasio$rasio, list(rasio$metode, ns_lab), mean), 3))
  cat("\n== Banyak kondisi (dari 54) ET_p signifikan lebih kecil/lebih besar dari RF (Holm 5%) ==\n")
  re <- rasio[rasio$metode == "ET_p", ]
  print(table(factor(re$status, c("lebih kecil", "lebih besar", "tidak berbeda")), factor(re$nodesize, names(NODESIZE))))
  cat("\n== ET_p/RF menurut N x SNR, nodesize 5 kasus ==\n")
  e5 <- re[re$nodesize == "ns5", ]
  print(round(tapply(e5$rasio, e5[, c("N", "snr")], mean), 3))
  cat("\n== Oracle: rasio nodesize terbaik terhadap RF nodesize terbaik ==\n")
  print(round(tapply(ora_p$rasio, list(ora_p$metode, ora_p$snr), mean), 3))
  cat("\n== Nodesize terpilih oracle ET_p ==\n"); print(table(ora$nodesize_oracle[ora$metode == "ET_p"]))
  cat("\n== Bias kuadrat dan ragam ET_p, nodesize 5 kasus ==\n")
  ab <- aggregate(cbind(bias2, ragam, MSE0) ~ snr, data = bv[bv$nodesize == "ns5", ], FUN = mean)
  print(ab, digits = 4, row.names = FALSE)
  cat("\n== Teorema Scornet ET_p (median) ==\n")
  print(sapply(teori[, c("kemiringan", "ragam_pohon", "rho_pohon")], median), digits = 3)
  cat("\n== Banyak daun dan waktu ET_p, nodesize 5 kasus ==\n")
  k5 <- per_r[per_r$metode == "ET_p" & per_r$nodesize == "ns5", ]
  print(round(tapply(k5$daun, k5$N, mean), 0)); print(round(tapply(k5$detik, k5$N, mean), 2))
  cat("\nSelesai. Keluaran di", HASIL_DIR, "\n")
}
