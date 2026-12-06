library(rxode2)
library(tidyverse)

n_rep   <- 1000    
n_per   <- 12      
set.seed(2026)

# ------------------------------------------------------------------------------
# 1. NCA engine 
# ------------------------------------------------------------------------------
na_est <- c(AUCinf = NA_real_, t_half = NA_real_, pct_extrap = NA_real_,
            adj_r2 = NA_real_, n_pts = NA_real_)

# Slope and adjusted R^2 of a straight-line fit (closed form, no lm())
fit_tail <- function(t, y) {
  k <- length(t); tm <- mean(t); ym <- mean(y)
  sxx   <- sum((t - tm)^2)
  slope <- sum((t - tm) * (y - ym)) / sxx
  sst   <- sum((y - ym)^2)
  sse   <- sum((y - ym - slope * (t - tm))^2)
  r2    <- if (sst > 0) 1 - sse / sst else 1
  c(slope = slope, adj = 1 - (1 - r2) * (k - 1) / (k - 2))
}

nca_sim <- function(time, conc, lz_method, auc_rule, c0_method, min_pts = 3) {
  # C0 when there is no time-0 sample
  if (time[1] > 0) {
    c0 <- if (c0_method == "backextrap") {
      s <- log(conc[2] / conc[1]) / (time[2] - time[1])
      conc[1] * exp(-s * time[1])
    } else conc[1]                       # "first_obs": assume C0 = first sample
    time <- c(0, time); conc <- c(c0, conc)
  }
  n  <- length(time)
  c1 <- conc[-n]; c2 <- conc[-1]; dt <- diff(time)
  
  # AUC0-last: linear trapezoid, or linear-up / log-down
  seg <- (c1 + c2) / 2 * dt
  if (auc_rule == "linlog") {
    down <- c2 < c1 & c1 > 0 & c2 > 0
    seg[down] <- (c1[down] - c2[down]) / log(c1[down] / c2[down]) * dt[down]
  }
  auc <- sum(seg)
  
  # Terminal slope
  kmax <- n - which.max(conc)
  ks <- switch(lz_method,
               best_adjr2 = if (kmax >= min_pts) min_pts:kmax else integer(0),
               last3      = if (kmax >= 3) 3L else integer(0),
               last4      = if (kmax >= 4) 4L else integer(0))
  if (length(ks) == 0) return(na_est)
  fits <- t(vapply(ks, function(k) {
    idx <- (n - k + 1):n
    fit_tail(time[idx], log(conc[idx]))
  }, c(slope = 0, adj = 0)))
  lz <- -fits[, "slope"]; adj <- fits[, "adj"]
  ok <- lz > 0 & is.finite(adj)
  if (!any(ok)) return(na_est)
  ks <- ks[ok]; lz <- lz[ok]; adj <- adj[ok]
  j <- 1
  if (lz_method == "best_adjr2") {      # best adj R^2; ties within 1e-4 -> more points
    keep <- adj >= max(adj) - 1e-4
    j <- which(keep)[which.max(ks[keep])]
  }
  auc_inf <- auc + conc[n] / lz[j]
  c(AUCinf = auc_inf, t_half = log(2) / lz[j],
    pct_extrap = 100 * (conc[n] / lz[j]) / auc_inf,
    adj_r2 = adj[j], n_pts = ks[j])
}


# ------------------------------------------------------------------------------
# 2. Population PK model: 2-compartment, Michaelis-Menten elimination ONLY
#    (Dirks et al. 2008, J Clin Pharmacol 48:267-278). No linear clearance term.
#    Units: L, mg, h, mg/L.
# ------------------------------------------------------------------------------
theta <- c(V1 = 2.83, V2 = 2.43, Q = 0.103, VMAX = 4.38, KM = 74)
cv_bsv <- c(V1 = 0.186, V2 = 0.564, Q = 0.972, VMAX = 0.154)
sd_bsv <- cv_bsv
tag    <- "run2"          

mod <- rxode2({
  cp = central / v1
  d/dt(central) = -(q / v1) * central + (q / v2) * periph - vmax * cp / (km + cp)
  d/dt(periph)  =  (q / v1) * central - (q / v2) * periph
  d/dt(auc)     =  cp                       # running AUC, for the true AUC0-inf
})

# ------------------------------------------------------------------------------
# 3. Study design
# ------------------------------------------------------------------------------
doses   <- c(50, 100, 200, 400, 700, 1000)           # mg, IV bolus
dsets   <- list(wide     = c(50, 100, 200, 400, 700, 1000),
                low      = c(50, 100, 200),
                clinical = c(400, 700, 1000))
nca_t   <- c(0, 0.5, 1, 2, 4, 8, 24, 48, 72, 96, 168, 240, 336, 504)  # h
windows <- c(168, 336, 504)                           # last sample: 7, 14, 21 d
cvs     <- c(0.10, 0.20)                              # lognormal assay error
t_true  <- 20000                                      # h, for the true AUC0-inf
all_t   <- c(nca_t, t_true)

n_id <- n_rep * length(doses) * n_per
subj <- expand.grid(k = seq_len(n_per), dose = doses, rep = seq_len(n_rep))
subj$id <- seq_len(n_id)

# Individual parameters: log-normal between-subject variability
icov <- data.frame(
  id   = subj$id,
  v1   = unname(theta["V1"])   * exp(rnorm(n_id, 0, unname(sd_bsv["V1"]))),
  v2   = unname(theta["V2"])   * exp(rnorm(n_id, 0, unname(sd_bsv["V2"]))),
  q    = unname(theta["Q"])    * exp(rnorm(n_id, 0, unname(sd_bsv["Q"]))),
  vmax = unname(theta["VMAX"]) * exp(rnorm(n_id, 0, unname(sd_bsv["VMAX"]))))

# The dose goes into the first compartment, which is "central"
ev_dose <- data.frame(id = subj$id, time = 0, amt = subj$dose, evid = 1)
ev_obs  <- expand.grid(id = subj$id, time = all_t)
ev_obs$amt <- NA; ev_obs$evid <- 0
events  <- rbind(ev_dose, ev_obs[, names(ev_dose)])
events  <- events[order(events$id, events$time, -events$evid), ]

# ------------------------------------------------------------------------------
# 4. Simulate all concentration-time profiles 
# ------------------------------------------------------------------------------
cat("Simulating", n_id, "subjects...\n")
sol <- rxSolve(mod, params = c(km = unname(theta["KM"])), events = events,
               iCov = icov, returnType = "data.frame")
sol$id <- as.integer(as.character(sol$id))
sol <- sol[order(sol$id, sol$time), ]
stopifnot(nrow(sol) == n_id * length(all_t))
cp_all  <- matrix(sol$cp,  nrow = n_id, byrow = TRUE)   # rows = subjects
auc_all <- matrix(sol$auc, nrow = n_id, byrow = TRUE)
amt_all <- matrix(sol$central + sol$periph, nrow = n_id, byrow = TRUE)
nt <- length(nca_t)
cp_mat   <- cp_all[, seq_len(nt), drop = FALSE]          # noise-free, NCA times
# True AUC0-inf = AUC to 20000 h + remaining drug / linear clearance. By then
# concentrations are far below Km, so elimination is linear with clearance
# vmax / km, and every remaining mg is eliminated through it.
left <- cp_all[, nt + 1] / cp_all[, 1]
cat(sprintf("Largest concentration at 20000 h: %.2e of C0 (%.1f%% of subjects above 1e-6)\n",
            max(left), 100 * mean(left > 1e-6)))
stopifnot(max(cp_all[, nt + 1]) < 0.01 * theta["KM"])      # linear regime check
true_auc <- auc_all[, nt + 1] + amt_all[, nt + 1] / (icov$vmax / theta["KM"])
true_auc <- unname(true_auc)

stopifnot(all(abs(cp_mat[, 1] - subj$dose / icov$v1) < 1e-6 * subj$dose / icov$v1))
cat("Simulation checks passed\n")

# ------------------------------------------------------------------------------
# 5. NCA of every profile, for each assay-error level and sampling window.
# ------------------------------------------------------------------------------
res_list <- list(); j <- 0
for (cv in cvs) {
  sdlog <- sqrt(log(1 + cv^2))
  noise <- exp(matrix(rnorm(n_id * nt, 0, sdlog), nrow = n_id))
  obs   <- cp_mat * noise
  for (w in windows) {
    idx <- which(nca_t <= w)
    tt  <- nca_t[idx]
    out <- matrix(NA_real_, n_id, 5)
    for (i in seq_len(n_id)) {
      out[i, ] <- nca_sim(tt, obs[i, idx], "best_adjr2", "linlog", "backextrap")
    }
    colnames(out) <- names(na_est)
    j <- j + 1
    res_list[[j]] <- data.frame(id = subj$id, rep = subj$rep, dose = subj$dose,
                                window = w, cv = cv, out, true_auc = true_auc)
    cat(sprintf("NCA done: CV %.2f, window %d h\n", cv, w))
  }
}
res <- bind_rows(res_list)
res$CL_nca  <- res$dose / res$AUCinf
res$CL_true <- res$dose / res$true_auc

# ------------------------------------------------------------------------------
# 6. Power-model dose-proportionality assessment (Smith et al. 2000)
#    log(AUC) = a + beta * log(dose); proportional if the 90% CI of beta lies
#    within [1 + ln(0.8)/ln(r), 1 + ln(1.25)/ln(r)], r = highest / lowest dose.
# ------------------------------------------------------------------------------
power_fit <- function(dose, auc) {
  ok <- is.finite(auc) & auc > 0
  x <- log(dose[ok]); y <- log(auc[ok]); n <- length(x)
  if (n < 4 || length(unique(x)) < 2) return(c(beta = NA, lo = NA, hi = NA))
  xm <- mean(x); sxx <- sum((x - xm)^2)
  b  <- sum((x - xm) * (y - mean(y))) / sxx
  s2 <- sum((y - mean(y) - b * (x - xm))^2) / (n - 2)
  se <- sqrt(s2 / sxx); tq <- qt(0.95, n - 2)
  c(beta = b, lo = b - tq * se, hi = b + tq * se)
}

beta_rows <- list(); j <- 0
for (cv in cvs) for (w in windows) for (ds in names(dsets)) {
  d   <- dsets[[ds]]
  r   <- max(d) / min(d)
  thL <- 1 + log(0.8) / log(r); thU <- 1 + log(1.25) / log(r)
  sub <- res[res$cv == cv & res$window == w & res$dose %in% d, ]
  spl <- split(sub, sub$rep)
  fits <- t(vapply(spl, function(s) {
    a <- power_fit(s$dose, s$AUCinf)
    b <- power_fit(s$dose, s$true_auc)
    c(a, b)
  }, numeric(6)))
  colnames(fits) <- c("b_nca", "lo_nca", "hi_nca", "b_true", "lo_true", "hi_true")
  prop_nca  <- fits[, "lo_nca"]  >= thL & fits[, "hi_nca"]  <= thU
  prop_true <- fits[, "lo_true"] >= thL & fits[, "hi_true"] <= thU
  p <- mean(prop_nca, na.rm = TRUE)
  j <- j + 1
  beta_rows[[j]] <- data.frame(
    cv = cv, window_h = w, dose_set = ds, dose_ratio = r,
    lim_lo = thL, lim_hi = thU,
    beta_nca_mean = mean(fits[, "b_nca"], na.rm = TRUE),
    beta_true_mean = mean(fits[, "b_true"], na.rm = TRUE),
    beta_bias = mean(fits[, "b_nca"] - fits[, "b_true"], na.rm = TRUE),
    pct_prop_nca = 100 * p,
    pct_prop_nca_mcse = 100 * sqrt(p * (1 - p) / sum(!is.na(prop_nca))),
    pct_prop_true = 100 * mean(prop_true, na.rm = TRUE),
    n_study = sum(!is.na(prop_nca)))
}
beta_summary <- bind_rows(beta_rows)
write.csv(beta_summary, paste0("cetuximab_beta_summary_", tag, ".csv"), row.names = FALSE)
print(beta_summary, digits = 3)

# ------------------------------------------------------------------------------
# 7. Per-dose NCA results: apparent clearance, half-life, extrapolation
# ------------------------------------------------------------------------------
by_dose <- res %>%
  group_by(cv, window_h = window, dose) %>%
  summarise(
    pct_failed       = 100 * mean(is.na(AUCinf)),
    CL_nca_median    = median(CL_nca, na.rm = TRUE),
    CL_true_median   = median(CL_true),
    CL_ratio_median  = median(CL_nca / CL_true, na.rm = TRUE),
    AUC_bias_pct     = 100 * mean((AUCinf - true_auc) / true_auc, na.rm = TRUE),
    AUC_rmse_pct     = 100 * sqrt(mean(((AUCinf - true_auc) / true_auc)^2,
                                       na.rm = TRUE)),
    thalf_median     = median(t_half, na.rm = TRUE),
    pct_extrap_median = median(pct_extrap, na.rm = TRUE),
    .groups = "drop")
write.csv(by_dose, paste0("cetuximab_by_dose_", tag, ".csv"), row.names = FALSE)
print(as.data.frame(by_dose), digits = 3)

capture.output(sessionInfo(), file = paste0("sessionInfo_cetuximab_", tag, ".txt"))

