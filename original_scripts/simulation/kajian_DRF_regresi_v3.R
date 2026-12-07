# Kajian DRF-R v3: ablasi sumber keacakan, Extra-Trees, empat taraf nodesize, bias-ragam, oracle
VERSI <- "2026-12-03c"
cat("== kajian_DRF_regresi_v3 versi", VERSI, "==\n")
if (!exists("SEBAGAI_WORKER")) SEBAGAI_WORKER <- FALSE
if (!exists("ANALISIS_SAJA")) ANALISIS_SAJA <- FALSE
if (!exists("UJI_SAJA")) UJI_SAJA <- FALSE
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           OMP_THREAD_LIMIT = "1", R_RANGER_NUM_THREADS = "1")
options(ranger.num.threads = 1)

# Code 1. Pengaturan
BASIS <- Sys.getenv("DRF_BASIS", unset = if (.Platform$OS.type == "windows") "D:/USULAN PROPOSAL DISERTASI 25/DISERTASI/3-DRF" else
  path.expand("~/3-DRF"))
SKRIP_PATH <- file.path(BASIS, "KODE", "kajian_DRF_regresi_v3.R")
HASIL_DIR  <- file.path(BASIS, "HASIL", "DRFreg_v3")
DRF_DIR    <- file.path(BASIS, "DRF3")
DRF_LIB    <- "DRFreg3.so"
C_BARU     <- file.path(BASIS, "KODE", "regTree_drf_v3.c")

if (!exists("N_INTI")) N_INTI <- if (.Platform$OS.type == "windows") 3 else 20
R_ULANG <- 100
P       <- 10
NTREE   <- 200
MTRY    <- floor(P / 3)
B_GRID  <- c(1, 2, 5, 10, 20, 50, 100, 150, 200)
M_EVAL  <- 300
SEED    <- 2026

DATA_K  <- expand.grid(fungsi = c("linear", "tangga", "campuran"),
                       N = c(200, 500, 1000, 2000, 4000, 10000),
                       snr = c(1, 4, 10), stringsAsFactors = FALSE)
NODESIZE <- c(ns5 = 0, ns2 = 0.02, ns5p = 0.05, ns10 = 0.10)
LABEL_NS <- c(ns5 = "5 kasus", ns2 = "2% n", ns5p = "5% n", ns10 = "10% n")
METODE <- c("RF", "RF_TB", "ET", "DRF_a000", "DRF_a005", "DRF_a010", "DRF_a020")
AMBANG <- c(DRF_a000 = 0, DRF_a005 = 0.05, DRF_a010 = 0.10, DRF_a020 = 0.20)
FAKTOR <- c("fungsi", "N", "snr", "nodesize")

suppressPackageStartupMessages({ library(randomForest); library(ranger) })
source(file.path(BASIS, "KODE", "DRF_regresi.R"))

siapkan_drf3 <- function() {
  src3 <- file.path(DRF_DIR, "src")
  if (!dir.exists(src3)) {
    dir.create(src3, recursive = TRUE)
    asal <- list.files(file.path(BASIS, "DRF", "src"), full.names = TRUE)
    asal <- asal[!grepl("\\.(o|so|dll)$", asal)]
    file.copy(asal, src3)
  }
  if (!file.exists(C_BARU)) stop("Unggah regTree_drf_v3.c ke: ", C_BARU)
  file.copy(C_BARU, file.path(src3, "regTree_drf.c"), overwrite = TRUE)
  siapkan_drf(DRF_DIR, DRF_LIB)
}

setel_ambang <- function(a) invisible(.C("setel_ambang_drf", as.double(a), PACKAGE = DRF_DLL))
baca_ambang  <- function() .C("baca_ambang_drf", a = double(1), PACKAGE = DRF_DLL)$a

# Uji kesahihan kode v3 sebelum simulasi panjang
uji_v3 <- function(n = 400) {
  set.seed(7); x <- bangkit_x(n); y <- f_sim(x, "campuran") + rnorm(n, 0, 0.5); xu <- bangkit_x(200)
  dll3 <- DRF_DLL
  lama <- file.path(BASIS, "DRF", "src", "DRFreg.so")
  if (file.exists(lama)) {
    dll1 <- dyn.load(lama)[["name"]]
    assign("DRF_DLL", dll1, envir = globalenv())
    set.seed(11); p1 <- predict(DRF.default(x, y, ntree = 50, mtry = MTRY), xu)
    assign("DRF_DLL", dll3, envir = globalenv())
    setel_ambang(0.1); set.seed(11); p3 <- predict(DRF.default(x, y, ntree = 50, mtry = MTRY), xu)
    cat(sprintf("Uji 1 (ambang 0,1 = DRFreg.so lama): selisih maks %.2e\n", max(abs(p1 - p3))))
    if (max(abs(p1 - p3)) > 1e-10) stop("Kode v3 dengan ambang 0,1 tidak sama dengan kode lama.")
  } else cat("Uji 1 dilewati: DRFreg.so lama tidak ditemukan.\n")
  setel_ambang(2); set.seed(12); pd <- predict(DRF.default(x, y, ntree = 5, mtry = P), xu)
  set.seed(12); pr <- predict(randomForest(x, y, ntree = 5, mtry = P, replace = FALSE, sampsize = n), xu)
  cat(sprintf("Uji 2 (ambang > 1, mtry = p setara RF tanpa bootstrap): selisih maks %.2e\n", max(abs(pd - pr))))
  if (max(abs(pd - pr)) > 1e-8) warning("Uji 2: DRF ambang > 1 belum identik dengan RF tanpa bootstrap; laporkan angka ini.")
  setel_ambang(0); set.seed(13); p0 <- predict(DRF.default(x, y, ntree = 5, mtry = P), xu)
  cat(sprintf("Uji 3 (ambang 0 mengacak pohon): selisih maks terhadap Uji 2 %.2e\n", max(abs(p0 - pd))))
  if (max(abs(p0 - pd)) < 1e-8) stop("Ambang 0 tidak mengubah pohon; bootstrap simpul tidak aktif.")
  setel_ambang(0.1)
  cat("Uji kode v3 lolos.\n")
}

# Code 2. Pembangkitan data (data sama untuk seluruh metode dan nodesize dalam satu ulangan)
f_sim <- function(x, fungsi) {
  tangga <- 2 * (x[, 1] > 0.5) + (x[, 2] > 0.5) - 2 * (x[, 1] > 0.5) * (x[, 2] > 0.5)
  switch(fungsi,
         linear   = 2 * x[, 1] + x[, 2] - x[, 3],
         tangga   = tangga,
         campuran = tangga + 2 * sin(pi * x[, 3] * x[, 4]) + 4 * (x[, 5] - 0.5)^2)
}
bangkit_x <- function(n) matrix(runif(n * P), n, P, dimnames = list(NULL, paste0("X", 1:P)))

set.seed(SEED)
VAR_F <- sapply(c(linear = "linear", tangga = "tangga", campuran = "campuran"),
                function(f) var(f_sim(bangkit_x(1e5), f)))
set.seed(SEED + 999)
X0 <- bangkit_x(M_EVAL)
F0 <- sapply(names(VAR_F), function(f) f_sim(X0, f))

bangkit <- function(N, fungsi, snr) {
  x <- bangkit_x(N)
  f <- f_sim(x, fungsi)
  list(x = x, f = f, y = f + rnorm(N, 0, sqrt(VAR_F[[fungsi]] / snr)))
}

# Code 3. Pendugaan dan ukuran per hutan
latih_hutan <- function(metode, x, y, ns, seed) {
  set.seed(seed)
  if (metode == "RF") return(randomForest(x, y, ntree = NTREE, mtry = MTRY, nodesize = ns))
  if (metode == "RF_TB") return(randomForest(x, y, ntree = NTREE, mtry = MTRY, nodesize = ns,
                                             replace = FALSE, sampsize = nrow(x)))
  if (metode == "ET") return(ranger(x = as.data.frame(x), y = y, num.trees = NTREE, mtry = MTRY,
                                    min.node.size = ns, splitrule = "extratrees", num.random.splits = 1,
                                    replace = FALSE, sample.fraction = 1, num.threads = 1, seed = seed))
  setel_ambang(AMBANG[[metode]])
  DRF.default(x, y, ntree = NTREE, mtry = MTRY, nodesize = ns)
}

prediksi <- function(fit, x, semua = FALSE) {
  if (inherits(fit, "ranger")) {
    p <- predict(fit, data = as.data.frame(x), predict.all = semua, num.threads = 1)$predictions
    return(p)
  }
  if (semua) predict(fit, x, predict.all = TRUE)$individual else predict(fit, x)
}

banyak_daun <- function(fit) {
  if (inherits(fit, "ranger")) return(mean((lengths(fit$forest$split.varIDs) + 1) / 2))
  mean((fit$forest$ndbigtree + 1) / 2)
}

ukur_hutan <- function(fit, x_lat, y_lat, x_uji, f_uji, s2) {
  ind <- prediksi(fit, x_uji, TRUE)
  kum <- sweep(t(apply(ind, 1, cumsum)), 2, seq_len(NTREE), "/")
  e   <- ind - f_uji
  ke  <- suppressWarnings(cor(e))
  c(setNames(colMeans((kum[, B_GRID, drop = FALSE] - f_uji)^2), paste0("MSE_B", B_GRID)),
    MSE_pohon   = mean(e^2),
    rho_pohon   = (sum(ke, na.rm = TRUE) - NTREE) / (NTREE * (NTREE - 1)),
    ragam_pohon = mean(apply(ind, 1, var)),
    rasio_latih = mean((y_lat - prediksi(fit, x_lat))^2) / s2,
    daun        = banyak_daun(fit))
}

# Code 4. Satu ulangan: satu set data, dua lipatan dua arah, semua nodesize dan metode
satu_ulangan <- function(kd, r) {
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
      for (m in METODE) {
        t0 <- Sys.time()
        fit <- latih_hutan(m, d$x[lat, ], d$y[lat], ns, SEED + 2e7 + 1e5 * kd + 10 * r + a)
        detik <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        u <- ukur_hutan(fit, d$x[lat, ], d$y[lat], d$x[uji, ], d$f[uji], s2)
        hasil[[length(hasil) + 1]] <- data.frame(kond, nodesize = nm, nodesize_n = ns, n_latih = n_lat,
                                                 r = r, arah = a, metode = m, t(u), detik = detik,
                                                 check.names = FALSE)
        if (a == 1) pred0[[paste(nm, m, sep = "|")]] <- as.numeric(prediksi(fit, X0))
      }
    }
  }
  list(ukuran = do.call(rbind, hasil), pred0 = pred0)
}

# Code 5. Replikasi Monte Carlo (paralel, melanjutkan tugas yang belum selesai)
DIR_MC <- file.path(HASIL_DIR, "mc")
nama_berkas <- function(kd, r) file.path(DIR_MC, sprintf("d%02d_r%03d.rds", kd, r))

kerjakan <- function(j, tugas) {
  kd <- tugas$kd[j]; r <- tugas$r[j]
  if (file.exists(nama_berkas(kd, r))) return(NULL)
  res <- tryCatch(satu_ulangan(kd, r), error = function(e) e)
  if (inherits(res, "error")) return(sprintf("GAGAL d%02d r%03d: %s", kd, r, conditionMessage(res)))
  saveRDS(res, nama_berkas(kd, r))
  sprintf("d%02d r%03d selesai", kd, r)
}

cek_kemajuan <- function() {
  f <- list.files(DIR_MC, pattern = "\\.rds$", full.names = TRUE)
  total <- nrow(DATA_K) * R_ULANG
  cat(sprintf("Selesai %d dari %d tugas (%.1f%%)\n", length(f), total, 100 * length(f) / total))
  if (length(f) > 1) {
    w <- sort(file.mtime(f))
    cat(sprintf("Perkiraan sisa waktu: %.1f jam\n",
                as.numeric(difftime(max(w), min(w), units = "hours")) / (length(f) - 1) * (total - length(f))))
  }
}

if (!SEBAGAI_WORKER && !ANALISIS_SAJA) {
  siapkan_drf3()
  setel_ambang(0.2); a_cek <- baca_ambang(); setel_ambang(0.1)
  if (abs(a_cek - 0.2) > 1e-12) stop("Ambang bootstrap simpul tidak terbaca dari kode C.")
  uji_v3()
  dir.create(DIR_MC, showWarnings = FALSE, recursive = TRUE)
  tugas <- expand.grid(r = seq_len(R_ULANG), kd = seq_len(nrow(DATA_K)))
  tugas <- tugas[order(-DATA_K$N[tugas$kd], tugas$kd, tugas$r), ]
  tugas <- tugas[!file.exists(nama_berkas(tugas$kd, tugas$r)), ]
  cat(sprintf("Tugas: %d; belum selesai: %d\n", nrow(DATA_K) * R_ULANG, nrow(tugas)))
  if (nrow(tugas)) {
    j1 <- which(DATA_K$N[tugas$kd] == 1000)[1]
    if (is.na(j1)) j1 <- 1
    cat("Uji satu tugas (N = 1.000)...\n")
    pesan <- kerjakan(j1, tugas); cat(pesan, "\n")
    if (is.null(pesan) || grepl("^GAGAL", pesan)) stop("Tugas uji gagal.")
    u1 <- readRDS(nama_berkas(tugas$kd[j1], tugas$r[j1]))$ukuran
    print(aggregate(cbind(MSE_B200, daun, detik) ~ metode + nodesize, data = u1, FUN = mean), digits = 4)
    tugas <- tugas[-j1, ]
  }
  if (UJI_SAJA) { cat("UJI_SAJA = TRUE: berhenti setelah tugas uji.\n"); quit(save = "no") }
  if (nrow(tugas)) {
    t_mulai <- Sys.time()
    cl <- parallel::makeCluster(N_INTI)
    parallel::clusterCall(cl, function(p) {
      assign("SEBAGAI_WORKER", TRUE, envir = globalenv())
      source(p)
      muat_drf(DRF_DIR, DRF_LIB)
      NULL
    }, SKRIP_PATH)
    versi_w <- unlist(parallel::clusterEvalQ(cl, if (exists("VERSI")) VERSI else "lama"))
    if (any(versi_w != VERSI)) {
      parallel::stopCluster(cl)
      stop("Worker memakai skrip versi lain. Simpan file ini di: ", SKRIP_PATH)
    }
    cat(sprintf("Menjalankan %d tugas dengan %d inti...\n", nrow(tugas), N_INTI))
    log <- tryCatch(parallel::parLapplyLB(cl, seq_len(nrow(tugas)), kerjakan, tugas = tugas),
                    finally = parallel::stopCluster(cl))
    gagal <- grep("^GAGAL", unlist(log), value = TRUE)
    if (length(gagal)) writeLines(gagal, file.path(HASIL_DIR, "gagal.txt"))
    cat(sprintf("Selesai dalam %.1f jam; gagal: %d\n",
                as.numeric(difftime(Sys.time(), t_mulai, units = "hours")), length(gagal)))
  }
}

# Code 6. Ringkasan
if (!SEBAGAI_WORKER) {
  f <- list.files(DIR_MC, pattern = "\\.rds$", full.names = TRUE)
  semua <- lapply(f, readRDS)
  H <- do.call(rbind, lapply(semua, `[[`, "ukuran"))
  cat(sprintf("\nBerkas: %d; baris: %d\n", length(f), nrow(H)))
  ukuran <- c(paste0("MSE_B", B_GRID), "MSE_pohon", "rho_pohon", "ragam_pohon", "rasio_latih", "daun", "detik")
  kunci <- c(FAKTOR, "nodesize_n", "n_latih", "r", "metode")
  per_r <- aggregate(H[, ukuran], by = H[, kunci], FUN = mean)
  per_r$MSE_f <- per_r$MSE_B200
  write.csv(per_r, file.path(HASIL_DIR, "per_ulangan.csv"), row.names = FALSE)
  mcse <- function(v) sd(v) / sqrt(length(v))

  kinerja <- aggregate(per_r[, c("MSE_f", "MSE_pohon", "rho_pohon", "ragam_pohon", "rasio_latih", "daun", "detik")],
                       by = per_r[, c(FAKTOR, "nodesize_n", "n_latih", "metode")], FUN = mean)
  kinerja$MCSE_MSE_f <- aggregate(per_r$MSE_f, by = per_r[, c(FAKTOR, "nodesize_n", "n_latih", "metode")], FUN = mcse)$x
  write.csv(kinerja, file.path(HASIL_DIR, "kinerja.csv"), row.names = FALSE)

  # Rasio setiap metode terhadap RF pada nodesize yang sama, Wilcoxon berpasangan dan koreksi Holm
  rf <- per_r[per_r$metode == "RF", c(FAKTOR, "r", "MSE_f")]
  pas <- merge(per_r[per_r$metode != "RF", c(FAKTOR, "r", "metode", "MSE_f")], rf,
               by = c(FAKTOR, "r"), suffixes = c("", "_RF"))
  pas$rasio <- pas$MSE_f / pas$MSE_f_RF
  rasio <- do.call(rbind, lapply(split(pas, pas[, c(FAKTOR, "metode")], drop = TRUE), function(d)
    data.frame(d[1, c(FAKTOR, "metode")], rasio = mean(d$rasio), MCSE = mcse(d$rasio),
               persen_menang = 100 * mean(d$rasio < 1),
               p_wilcoxon = wilcox.test(d$MSE_f, d$MSE_f_RF, paired = TRUE, exact = FALSE)$p.value)))
  rasio$p_holm <- ave(rasio$p_wilcoxon, rasio$metode, FUN = function(p) p.adjust(p, "holm"))
  rasio$status <- with(rasio, ifelse(p_holm >= 0.05, "tidak berbeda", ifelse(rasio < 1, "lebih kecil", "lebih besar")))
  rownames(rasio) <- NULL
  write.csv(rasio, file.path(HASIL_DIR, "rasio_terhadap_RF.csv"), row.names = FALSE)

  # Oracle: nodesize terbaik setiap metode menurut MSE_f sebenarnya
  ora <- do.call(rbind, lapply(split(per_r, per_r[, c("fungsi", "N", "snr", "r", "metode")], drop = TRUE), function(d)
    data.frame(d[1, c("fungsi", "N", "snr", "r", "metode")], MSE_oracle = min(d$MSE_f),
               nodesize_oracle = d$nodesize[which.min(d$MSE_f)])))
  ora_rf <- ora[ora$metode == "RF", c("fungsi", "N", "snr", "r", "MSE_oracle")]
  ora_p <- merge(ora[ora$metode != "RF", ], ora_rf, by = c("fungsi", "N", "snr", "r"), suffixes = c("", "_RF"))
  ora_p$rasio <- ora_p$MSE_oracle / ora_p$MSE_oracle_RF
  oracle <- do.call(rbind, lapply(split(ora_p, ora_p[, c("fungsi", "N", "snr", "metode")], drop = TRUE), function(d)
    data.frame(d[1, c("fungsi", "N", "snr", "metode")], rasio_oracle = mean(d$rasio), MCSE = mcse(d$rasio),
               p_wilcoxon = wilcox.test(d$MSE_oracle, d$MSE_oracle_RF, paired = TRUE, exact = FALSE)$p.value)))
  oracle$p_holm <- ave(oracle$p_wilcoxon, oracle$metode, FUN = function(p) p.adjust(p, "holm"))
  rownames(oracle) <- NULL
  write.csv(oracle, file.path(HASIL_DIR, "oracle_terhadap_RF.csv"), row.names = FALSE)
  pilih <- as.data.frame(table(ora$metode, ora$nodesize_oracle)); names(pilih) <- c("metode", "nodesize", "frekuensi")
  write.csv(pilih, file.path(HASIL_DIR, "oracle_nodesize_terpilih.csv"), row.names = FALSE)

  # Dekomposisi bias-ragam pada titik evaluasi tetap X0 (arah 1, antarulangan)
  kd_r <- do.call(rbind, lapply(basename(f), function(b) as.integer(regmatches(b, gregexpr("[0-9]+", b))[[1]])))
  bv <- list()
  for (kd in seq_len(nrow(DATA_K))) {
    pilih_f <- which(kd_r[, 1] == kd)
    if (length(pilih_f) < 2) next
    f0 <- F0[, DATA_K$fungsi[kd]]
    for (key in names(semua[[pilih_f[1]]]$pred0)) {
      Pm <- sapply(semua[pilih_f], function(s) s$pred0[[key]])
      mu <- rowMeans(Pm)
      bg <- strsplit(key, "\\|")[[1]]
      bv[[length(bv) + 1]] <- data.frame(DATA_K[kd, ], nodesize = bg[1], metode = bg[2], R = ncol(Pm),
                                         bias2 = mean((mu - f0)^2), ragam = mean(apply(Pm, 1, var)),
                                         MSE0 = mean((Pm - f0)^2))
    }
  }
  bv <- do.call(rbind, bv)
  write.csv(bv, file.path(HASIL_DIR, "bias_ragam.csv"), row.names = FALSE)

  # Teorema 3.1 Scornet (2017): MSE_f(B) - MSE_f(200) = V (1/B - 1/200)
  kolom_B <- paste0("MSE_B", B_GRID)
  kurva <- aggregate(per_r[, c(kolom_B, "ragam_pohon", "rho_pohon")], by = per_r[, c(FAKTOR, "metode")], FUN = mean)
  uji_teori <- do.call(rbind, lapply(seq_len(nrow(kurva)), function(i) {
    emp <- unlist(kurva[i, kolom_B]) - kurva$MSE_B200[i]
    teo <- kurva$ragam_pohon[i] * (1 / B_GRID - 1 / NTREE)
    s <- B_GRID < NTREE
    m <- lm(emp[s] ~ 0 + teo[s])
    data.frame(kurva[i, c(FAKTOR, "metode", "ragam_pohon", "rho_pohon")], kemiringan = unname(coef(m)),
               R2 = summary(m)$r.squared)
  }))
  write.csv(uji_teori, file.path(HASIL_DIR, "hbb_pohon_uji_teori.csv"), row.names = FALSE)

  # ANOVA log rasio DRF-R (ambang 0,1) terhadap RF
  pa <- pas[pas$metode == "DRF_a010", ]
  pa[c("N", "snr")] <- lapply(pa[c("N", "snr")], factor)
  tab <- summary(aov(log(rasio) ~ (fungsi + N + snr + nodesize)^2, data = pa))[[1]]
  eta <- data.frame(sumber = trimws(rownames(tab)), db = tab$Df, JK = tab$`Sum Sq`,
                    F = tab$`F value`, eta2 = tab$`Sum Sq` / sum(tab$`Sum Sq`), p = tab$`Pr(>F)`)
  eta <- eta[order(-eta$eta2), ]
  write.csv(eta, file.path(HASIL_DIR, "anova_eta2.csv"), row.names = FALSE)

  options(width = 200, max.print = 1e5)
  ns_lab <- factor(rasio$nodesize, names(NODESIZE))
  cat("\n== Rataan rasio MSE_f terhadap RF menurut metode x nodesize ==\n")
  print(round(tapply(rasio$rasio, list(rasio$metode, ns_lab), mean), 3))
  cat("\n== Banyak kondisi (dari 54) dengan MSE_f signifikan lebih kecil/lebih besar dari RF (Holm 5%) ==\n")
  print(table(rasio$metode, factor(rasio$status, c("lebih kecil", "lebih besar", "tidak berbeda")), ns_lab))
  cat("\n== DRF-R (ambang 0,1)/RF menurut N x SNR, nodesize 5 kasus ==\n")
  d10 <- rasio[rasio$metode == "DRF_a010" & rasio$nodesize == "ns5", ]
  print(round(tapply(d10$rasio, d10[, c("N", "snr")], mean), 3))
  cat("\n== Oracle: rataan rasio nodesize terbaik terhadap RF nodesize terbaik ==\n")
  print(round(tapply(oracle$rasio_oracle, list(oracle$metode, oracle$snr), mean), 3))
  cat("\n== Nodesize terpilih oracle ==\n"); print(xtabs(frekuensi ~ metode + nodesize, pilih))
  cat("\n== Bias kuadrat dan ragam (rataan atas fungsi dan N), nodesize 5 kasus ==\n")
  b5 <- bv[bv$nodesize == "ns5", ]
  ab <- aggregate(cbind(bias2, ragam, MSE0) ~ metode + snr, data = b5, FUN = mean)
  ab[3:5] <- round(ab[3:5], 4); print(ab, row.names = FALSE)
  cat("\n== Teorema Scornet: kemiringan dan R2 (median) ==\n")
  print(aggregate(cbind(kemiringan, R2, ragam_pohon, rho_pohon) ~ metode, data = uji_teori, FUN = median), digits = 3)
  cat("\n== Banyak daun dan waktu (rataan), nodesize 5 kasus ==\n")
  k5 <- kinerja[kinerja$nodesize == "ns5", ]
  print(round(tapply(k5$daun, list(k5$metode, k5$N), mean), 0))
  print(round(tapply(k5$detik, list(k5$metode, k5$N), mean), 2))
  cat("\n== ANOVA log rasio DRF-R/RF ==\n"); print(eta, digits = 3, row.names = FALSE)
  cat("\nSelesai. Keluaran di", HASIL_DIR, "\n")
}
