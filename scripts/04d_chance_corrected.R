# Chance level of the Youden index and chance-corrected Summed Youden Index.
#
# A signal from any cause after the error onset counts as detection, as in
# MNPed-based evaluation. A chart therefore 'detects' some errors by chance:
# without an error, Se0 > 0, and J0 = Se0 + Sp - 1 is not zero. As a
# sensitivity analysis, the SYI is recomputed as the sum over the eight bias
# levels within +/-TEa of (Se_b - Se0), where Se0 is the sensitivity measured
# at the same onsets without an error (scenario_direction.rds, element 'null').
# Selection rule, eligibility (<= 1 alarm episode per day) and the paired
# bootstrap are the same as for the primary SYI.

source("R/setup.R")

tab_dir <- file.path(out_dir, "tables")
grid <- chart_grid()
iqc_cv <- readRDS(file.path(out_dir, "iqc_cv.rds"))
b_iqc <- setNames(iqc_cv$b_iqc, iqc_cv$analyte)
prim <- readRDS(file.path(out_dir, "scenario_primary.rds"))
dir <- readRDS(file.path(out_dir, "scenario_direction.rds"))
rec <- read.csv(file.path(tab_dir, "recommended.csv"), encoding = "UTF-8")
dly <- read.csv(file.path(tab_dir, "delay_primary.csv"), encoding = "UTF-8")

cc_table <- function(res, null, B, nboot = 2000, seed = 2023, within = 1, max_episodes = 1) {
  s <- res$sim[abs(res$sim$multiple) <= within, ]
  s$sens <- block_sensitivity(s$first, B)
  nlev <- length(unique(s$multiple))
  per <- stats::aggregate(sens ~ config + start, s, sum)
  null$se0 <- block_sensitivity(null$any, B)
  per <- merge(per, null[, c("config", "start", "se0")], by = c("config", "start"))
  per$syicc <- per$sens - nlev * per$se0
  wide <- stats::reshape(per[, c("config", "start", "syicc")], idvar = "start",
                         timevar = "config", direction = "wide")
  m <- as.matrix(wide[, -1]); colnames(m) <- sub("^syicc\\.", "", colnames(m))
  est <- colMeans(m)
  burden <- res$ic$episodes_per_day[match(names(est), res$ic$config)]
  eligible <- burden <= max_episodes
  best <- names(est)[eligible][which.max(est[eligible])]
  set.seed(seed)
  bt <- replicate(nboot, colMeans(m[sample.int(nrow(m), replace = TRUE), , drop = FALSE]))
  diff <- bt - matrix(bt[best, ], nrow = nrow(bt), ncol = nboot, byrow = TRUE)
  se0 <- stats::aggregate(se0 ~ config, null, mean)
  out <- data.frame(config = names(est), syi_cc = est,
                    cc_lo = apply(bt, 1, stats::quantile, 0.025),
                    cc_hi = apply(bt, 1, stats::quantile, 0.975),
                    cc_diff_hi = apply(diff, 1, stats::quantile, 0.975),
                    eligible = eligible)
  out$cc_equivalent <- out$eligible & out$cc_diff_hi >= 0
  out$cc_best <- out$config == best
  out <- merge(out, se0, by = "config")
  out <- merge(out, res$ic[, c("config", "spec", "episodes_per_day")], by = "config")
  out$J0 <- out$se0 + out$spec - 1
  out
}

all <- do.call(rbind, lapply(analytes$analyte, function(k) {
  t <- cc_table(prim[[k]], dir[[k]]$null, b_iqc[[k]])
  t$analyte <- k
  t
}))
write.csv(all, file.path(tab_dir, "chance_corrected_all.csv"), row.names = FALSE)

pdet <- function(k, cfg, m) {
  d <- dly[dly$analyte == k & dly$config == cfg & abs(dly$multiple) == m, ]
  mean(d$p_detect)
}

summ <- do.call(rbind, lapply(analytes$analyte, function(k) {
  t <- all[all$analyte == k, ]
  r <- rec[rec$analyte == k, ]
  pr <- t[t$config == r$config, ]
  b <- t[t$cc_best, ]
  u <- t[t$config == r$unc_config, ]
  el <- t[t$eligible, ]
  el <- el[order(-el$syi_cc), ]
  data.frame(analyte = k, B = b_iqc[[k]],
             rec_config = r$config, rec_syi = r$syi, rec_se0 = pr$se0, rec_J0 = pr$J0,
             rec_syi_cc = pr$syi_cc, rec_rank_cc = which(el$config == r$config), n_eligible = nrow(el),
             rec_cc_equivalent = pr$cc_equivalent | pr$cc_best,
             cc_config = b$config, cc_syi_cc = b$syi_cc, cc_lo = b$cc_lo, cc_hi = b$cc_hi,
             cc_episodes_per_day = b$episodes_per_day,
             rec_p1 = pdet(k, r$config, 1), cc_p1 = pdet(k, b$config, 1),
             rec_p05 = pdet(k, r$config, 0.5), cc_p05 = pdet(k, b$config, 0.5),
             rec_p025 = pdet(k, r$config, 0.25), cc_p025 = pdet(k, b$config, 0.25),
             unc_config = r$unc_config, unc_J0 = u$J0, unc_syi = r$unc_syi,
             unc_chance_share = 8 * u$J0 / r$unc_syi,
             rec_chance_share = 8 * pr$J0 / r$syi)
}))
syi_all <- read.csv(file.path(tab_dir, "syi_primary_all.csv"), encoding = "UTF-8")
summ$cc_syi <- mapply(function(k, cfg) syi_all$syi[syi_all$analyte == k & syi_all$config == cfg],
                      summ$analyte, summ$cc_config)
summ$cc_in_primary_set <- mapply(function(k, cfg) {
  d <- syi_all[syi_all$analyte == k & syi_all$config == cfg, ]
  isTRUE(d$equivalent | d$best)
}, summ$analyte, summ$cc_config)
write.csv(summ, file.path(tab_dir, "chance_corrected.csv"), row.names = FALSE)

print(summ[, c("analyte", "rec_config", "rec_J0", "rec_syi_cc", "rec_rank_cc", "rec_cc_equivalent",
               "cc_config", "cc_syi_cc", "cc_episodes_per_day", "cc_in_primary_set",
               "rec_p1", "cc_p1", "rec_p025", "cc_p025")], digits = 3, row.names = FALSE)
cat("same:", sum(summ$rec_config == summ$cc_config),
    " rec within chance-corrected set:", sum(summ$rec_cc_equivalent),
    " chance-corrected choice within primary set:", sum(summ$cc_in_primary_set), "\n")
cat("rec J0:", range(summ$rec_J0), " rec chance share:", range(summ$rec_chance_share),
    " unc J0:", range(summ$unc_J0), " unc chance share:", range(summ$unc_chance_share), "\n")
