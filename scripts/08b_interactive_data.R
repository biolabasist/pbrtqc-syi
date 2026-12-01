# Data for the interactive full-year charts: scripts/interactive/study_<analyte>.json.
#
# Only aggregates are exported: per day, the number of incoming and monitored
# results, alarm onsets and out-of-control results, and the 5th, 50th and 95th
# percentiles of the control statistic (log scale); days with fewer than 10
# monitored results are omitted. No individual patient result is written.
# The HTML files are then assembled by scripts/09_interactive_html.py.

source("R/setup.R")

tab_dir <- file.path(out_dir, "tables")
json_dir <- file.path("scripts", "interactive")
dir.create(json_dir, showWarnings = FALSE, recursive = TRUE)

stream <- readRDS(file.path(data_dir, "stream_2023.rds"))
prim <- readRDS(file.path(out_dir, "scenario_primary.rds"))
rec <- utils::read.csv(file.path(tab_dir, "recommended.csv"), encoding = "UTF-8")
syi_all <- utils::read.csv(file.path(tab_dir, "syi_primary_all.csv"), encoding = "UTF-8")
dly <- utils::read.csv(file.path(tab_dir, "delay_primary.csv"), encoding = "UTF-8")
nul <- utils::read.csv(file.path(tab_dir, "null_alarm.csv"), encoding = "UTF-8")
grid <- chart_grid()
min_day <- 10
sig <- function(x) signif(x, 12)

pick <- function(r) {
  list(method = r$method, lam = if (is.na(r$lambda)) NULL else r$lambda, L = r$L,
       w = if (is.na(r$w)) NULL else as.integer(r$w), syi = r$syi, epd = r$episodes_per_day, far = r$far)
}

for (k in c("creatinine", "sodium")) {
  a <- analytes[analytes$analyte == k, ]
  d <- stream[stream$analyte == k, ]
  m <- prim[[k]]$model
  r <- rec[rec$analyte == k, ]
  cfg <- grid[grid$config == r$config, ]
  run <- run_chart(d$value, m, cfg)
  ins <- inside_limits(d$value, m$lim)
  n <- seq_len(run$n_mon)
  hw_n <- function(n) if (cfg$method == "EWMA") {
    cfg$L * m$s0 * sqrt(cfg$lambda / (2 - cfg$lambda) * (1 - (1 - cfg$lambda)^(2 * n)))
  } else cfg$L * m$s0 / sqrt(pmin(n, cfg$w))
  hw_inf <- if (cfg$method == "EWMA") cfg$L * m$s0 * sqrt(cfg$lambda / (2 - cfg$lambda)) else cfg$L * m$s0 / sqrt(cfg$w)
  onset <- run$status & !c(FALSE, utils::head(run$status, -1))

  day_all <- as.Date(d$time)
  day_mon <- day_all[ins]
  days <- sort(unique(day_all))
  daily <- list(); suppressed <- 0L
  for (i in seq_along(days)) {
    dd <- days[i]
    s <- run$stat[day_mon == dd]
    if (length(s) < min_day) { suppressed <- suppressed + 1L; next }
    q <- stats::quantile(s, c(0.05, 0.5, 0.95), names = FALSE)
    daily[[length(daily) + 1]] <- list(
      date = format(dd), incoming = sum(day_all == dd), kept = length(s),
      episodes = sum(onset[day_all == dd]), out = sum(run$status[day_all == dd]),
      q05 = sig(q[1]), median = sig(q[2]), q95 = sig(q[3]),
      lcl = sig(m$mu0 - hw_inf), ucl = sig(m$mu0 + hw_inf))
  }
  ns <- if (cfg$method == "MA") seq_len(cfg$w + 5) else seq_len(60)
  startup <- lapply(ns, function(j) list(n = j, lcl = sig(m$mu0 - hw_n(j)), ucl = sig(m$mu0 + hw_n(j))))
  det <- dly[dly$analyte == k & dly$config == r$config, ]
  det <- det[order(det$multiple), ]
  detector <- lapply(seq_len(nrow(det)), function(j)
    list(multiple = det$multiple[j], bias_pct = det$bias_pct[j], p_detect = det$p_detect[j], mnped = det$mnped[j]))
  s <- syi_all[syi_all$analyte == k, ]
  e <- s[s$method == "EWMA" & s$eligible, ]
  e <- e[which.max(e$syi), ]
  u <- s[s$best_unconstrained, ]
  ep <- alarm_episodes(run$status, d$time)
  study <- list(
    analyte = a$label, method = cfg$method, window = if (cfg$method == "MA") as.integer(cfg$w) else NULL,
    lambda = if (cfg$method == "EWMA") cfg$lambda else NULL, multiplier = cfg$L,
    mu0 = sig(m$mu0), sd = sig(m$s0), offset = m$offset,
    ltl = sig(m$lim[1] * a$si_factor), utl = sig(m$lim[2] * a$si_factor),
    unit = a$si_unit, workingUnit = a$unit, syi = sig(r$syi), tea = sig(r$tea_pct), horizon = as.integer(r$B),
    yearDays = length(days), incoming = nrow(d), monitored = run$n_mon,
    episodes = ep$n, episodesPerDay = sig(ep$per_day), excludedRate = sig(1 - run$n_mon / nrow(d)),
    suppressedDays = suppressed,
    noBias = nul$p_alarm_no_error[nul$analyte == k & nul$config == r$config],
    daily = daily, startup = startup, detector = detector,
    alt = list(ewmaEligible = pick(e), ewmaMax = pick(u)))
  jsonlite::write_json(study, file.path(json_dir, sprintf("study_%s.json", k)),
                       auto_unbox = TRUE, digits = NA, null = "null")
  cat("written", k, "days", length(daily), "suppressed", suppressed, "\n")
}
