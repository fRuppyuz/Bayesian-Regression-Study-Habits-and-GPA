# Packaging clarification, 2026-11-28: the function/column names "exact"
# below are retained for compatibility; sigma integration is a finite-grid
# approximation. Numerical algorithm and random-number order are unchanged.
# Group 04-P | SDS207 | Oralbay Sherkhan | Student ID: 240183025
# Person 4: Model Checking & Sensitivity Analysis
# Put this file next to Group04P_Data_Cleaned.csv, set the working directory
# to this folder in RStudio, then Source.
# Packages needed: install.packages(c('loo', 'posterior'))
for (pkg in c('loo', 'posterior')) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Install the package first: install.packages('", pkg, "')")
}
set.seed(207)
out <- 'Person4_Results'
dir.create(out, showWarnings = FALSE)

# ---------------------------------------------------------------
# 0. Data and standardization (same steps as Person 2 and Person 3)
# ---------------------------------------------------------------
d <- read.csv('Group04P_Data_Cleaned.csv')
required <- c('GPA', 'Study_Hours_Per_Week', 'Sleep_Hours_Per_Day')
stopifnot(all(required %in% names(d)))
d <- d[complete.cases(d[, required]), ]
y <- d$GPA
n <- length(y)
z <- scale(d[, c('Study_Hours_Per_Week', 'Sleep_Hours_Per_Day')])
zs <- z[, 1]; zl <- z[, 2]
cat('Observations used:', n, '\n')

# ---------------------------------------------------------------
# 1. Finite-grid approximate posterior sampler for Normal likelihood with independent
#    Normal priors on coefficients and a Half-Normal prior on sigma.
#    Given sigma, beta | sigma, y is exactly multivariate Normal.
#    The marginal posterior of sigma is one-dimensional, so it is
#    evaluated on a fine grid and sampled by inverse CDF. The draws
#    are independent draws from the finite-grid approximation (no MCMC).
#    Grid resolution and bounds cause approximation error.
#    The intended continuous target is the same as Person 3's posterior.
# ---------------------------------------------------------------
exact_posterior <- function(X, y, m0, psd, sig_scale, S = 4000) {
  n <- length(y); p <- ncol(X)
  XtX <- crossprod(X); Xty <- drop(crossprod(X, y))
  P0 <- diag(1 / psd^2, p)
  r <- y - drop(X %*% m0); Xtr <- drop(crossprod(X, r)); rtr <- sum(r^2)
  log_post_sigma <- function(s) {
    U <- chol(XtX / s^2 + P0)
    logdetQ <- 2 * sum(log(diag(U)))
    qf <- sum(backsolve(U, Xtr, transpose = TRUE)^2)
    -n * log(s) - 0.5 * logdetQ - 0.5 * (rtr / s^2 - qf / s^4) -
      s^2 / (2 * sig_scale^2)
  }
  s_hat <- sqrt(sum(resid(lm.fit(X, y))^2) / (n - p))
  grid <- seq(0.5 * s_hat, 2 * s_hat, length.out = 8001)
  lp <- vapply(grid, log_post_sigma, numeric(1))
  w <- exp(lp - max(lp))
  cdf <- cumsum(w); cdf <- (cdf - cdf[1]) / (cdf[length(cdf)] - cdf[1])
  edge_mass <- c(w[1], w[length(w)]) / sum(w)
  stopifnot(all(edge_mass < 1e-6))        # grid covers the posterior
  # Finite-grid posterior probabilities P(beta_j > 0 | y) and means by quadrature over sigma
  wn <- w / sum(w); prob_pos <- numeric(p); mean_q <- numeric(p)
  for (g in which(wn > 1e-12)) {
    U <- chol(XtX / grid[g]^2 + P0)
    m <- backsolve(U, backsolve(U, Xty / grid[g]^2 + P0 %*% m0, transpose = TRUE))
    sdv <- sqrt(diag(chol2inv(U)))
    prob_pos <- prob_pos + wn[g] * pnorm(m / sdv)
    mean_q <- mean_q + wn[g] * m
  }
  sigma <- approx(cdf, grid, xout = runif(S), ties = 'ordered')$y
  beta <- matrix(NA_real_, S, p)
  for (s in seq_len(S)) {
    U <- chol(XtX / sigma[s]^2 + P0)
    m <- backsolve(U, backsolve(U, Xty / sigma[s]^2 + P0 %*% m0,
                                transpose = TRUE))
    beta[s, ] <- m + backsolve(U, rnorm(p))
  }
  list(beta = beta, sigma = sigma, X = X, prob_pos = prob_pos, mean_q = mean_q)
}

summ <- function(x) c(mean = mean(x), sd = sd(x),
                      lo = unname(quantile(x, .025)),
                      hi = unname(quantile(x, .975)))

# ---------------------------------------------------------------
# 2. Baseline model (Person 2 specification). If Person 3's saved draws
#    (Person3_Results/Posterior_Draws.csv) are present, ALL baseline
#    checks below use those draws, so every baseline number matches
#    Person 3's report. My exact sampler is used (a) as an independent
#    verification of her posterior and (b) for the other priors/models.
# ---------------------------------------------------------------
X3 <- cbind(1, zs, zl)
m0 <- c(3.116, 0, 0)
fitA <- exact_posterior(X3, y, m0, c(.30, .15, .15), .30, S = 24000)
p3_file <- file.path('Person3_Results', 'Posterior_Draws.csv')
use_p3 <- file.exists(p3_file)
if (use_p3) {
  p3d <- read.csv(p3_file)
  stopifnot(all(c('beta0', 'beta1', 'beta2', 'sigma') %in% names(p3d)))
  draws3 <- as.matrix(p3d[, c('beta0', 'beta1', 'beta2', 'sigma')])
  cat('\nUsing Person 3 draws:', nrow(draws3), 'post-warmup draws\n')
}
nm4 <- c('beta0', 'beta1', 'beta2', 'sigma')
ex <- cbind(fitA$beta, fitA$sigma)
tab <- data.frame(parameter = nm4,
  exact_mean = colMeans(ex),
  exact_lo = apply(ex, 2, quantile, .025), exact_hi = apply(ex, 2, quantile, .975))
if (use_p3) {
  tab <- cbind(tab,
    p3_mean = colMeans(draws3),
    p3_lo = apply(draws3, 2, quantile, .025), p3_hi = apply(draws3, 2, quantile, .975))
}
cat('\nBaseline posterior (exact draws vs Person 3 draws):\n'); print(format(tab, digits = 5))
write.csv(tab, file.path(out, 'P4_baseline_reproduction.csv'), row.names = FALSE)
probs <- data.frame(parameter = c('beta1', 'beta2'),
  quadrature = fitA$prob_pos[2:3],
  p3_draws = if (use_p3) c(mean(draws3[, 'beta1'] > 0), mean(draws3[, 'beta2'] > 0)) else NA)
cat('\nP(beta > 0 | data):\n'); print(probs)
write.csv(probs, file.path(out, 'P4_baseline_probabilities.csv'), row.names = FALSE)

# ---------------------------------------------------------------
# 3. Prior sensitivity: same likelihood, different priors
# ---------------------------------------------------------------
priors <- list(
  A = list(label = 'A baseline (Person 2)',
           m0 = c(3.116, 0, 0), psd = c(.30, .15, .15), sig = .30),
  B = list(label = 'B weakly informative',
           m0 = c(3, 0, 0),     psd = c(1, .5, .5),      sig = 1),
  C = list(label = 'C skeptical (tight slopes)',
           m0 = c(3.116, 0, 0), psd = c(.30, .05, .05),  sig = .30),
  D = list(label = 'D very vague',
           m0 = c(3, 0, 0),     psd = c(10, 10, 10),     sig = 5),
  E = list(label = 'E extreme stress test',
           m0 = c(3.116, 0, 0), psd = c(.30, .01, .01),  sig = .30)
)
sens <- do.call(rbind, lapply(names(priors), function(k) {
  p <- priors[[k]]
  f <- exact_posterior(X3, y, p$m0, p$psd, p$sig, S = 50000)
  bb <- f$beta; sg <- f$sigma
  if (k == 'A' && use_p3) { bb <- draws3[, 1:3]; sg <- draws3[, 4] }  # Person 3's own draws
  b1 <- summ(bb[, 2]); b2 <- summ(bb[, 3])
  data.frame(prior = p$label,
             b1_mean = b1['mean'], b1_lo = b1['lo'], b1_hi = b1['hi'],
             P_b1_pos = f$prob_pos[2],
             b2_mean = b2['mean'], b2_lo = b2['lo'], b2_hi = b2['hi'],
             P_b2_pos = f$prob_pos[3],
             sigma_mean = mean(sg), row.names = NULL)
}))
cat('\nPrior sensitivity:\n'); print(format(sens, digits = 4))
write.csv(sens, file.path(out, 'P4_prior_sensitivity.csv'), row.names = FALSE)

# Forest plot of both slopes under every prior
png(file.path(out, 'P4_fig_prior_sensitivity.png'), 1500, 650, res = 170)
par(mfrow = c(1, 2), mar = c(4.2, 11, 3, 1.5), oma = c(0, 0, 0, 0))
k <- nrow(sens); ypos <- rev(seq_len(k))
for (j in 1:2) {
  mn <- sens[[paste0('b', j, '_mean')]]; lo <- sens[[paste0('b', j, '_lo')]]
  hi <- sens[[paste0('b', j, '_hi')]]
  plot(NA, xlim = range(c(lo, hi, 0)) + c(-.004, .004), ylim = c(.5, k + .5),
       yaxt = 'n', xlab = 'GPA change per 1 SD', ylab = '', xaxt = 'n',
       main = if (j == 1) 'Study slope (beta1)' else 'Sleep slope (beta2)')
  axis(1, at = if (j == 1) seq(0, 0.25, .05) else seq(-0.02, 0.01, .01))
  abline(v = 0, lty = 2, col = 'grey40')
  segments(lo, ypos, hi, ypos, lwd = 3, col = '#2b6cb0')
  points(mn, ypos, pch = 19)
  axis(2, at = ypos, labels = sens$prior, las = 1, cex.axis = .8)
}
dev.off()

# ---------------------------------------------------------------
# 4. Draws used for model checking (baseline prior, 4,000 draws)
# ---------------------------------------------------------------
S <- 4000
if (use_p3) {
  idx <- sample(nrow(draws3), S)            # random 4,000 of Person 3's 24,000 draws
  fit <- list(beta = draws3[idx, 1:3], sigma = draws3[idx, 4], X = X3)
} else {
  fit <- exact_posterior(X3, y, m0, c(.30, .15, .15), .30, S = S)
}
mu <- fit$X %*% t(fit$beta)                  # n x S
M <- t(mu)                                   # S x n
yrep <- M + matrix(rnorm(S * n), S, n) * fit$sigma   # sigma recycles by row

# 4a. Posterior predictive checks -------------------------------
skew <- function(v) { v <- v - mean(v); mean(v^3) / mean(v^2)^1.5 }
stats <- list(
  mean = mean, sd = sd, min = min, max = max, skewness = skew,
  share_above_4 = function(v) mean(v > 4)
)
ppc <- do.call(rbind, lapply(names(stats), function(nm) {
  f <- stats[[nm]]
  t_obs <- f(y); t_rep <- apply(yrep, 1, f)
  data.frame(statistic = nm, observed = t_obs,
             rep_mean = mean(t_rep),
             rep_lo = unname(quantile(t_rep, .025)),
             rep_hi = unname(quantile(t_rep, .975)),
             p_value = mean(t_rep >= t_obs), row.names = NULL)
}))
cat('\nPosterior predictive checks:\n'); print(format(ppc, digits = 4))
write.csv(ppc, file.path(out, 'P4_ppc_statistics.csv'), row.names = FALSE)

# Interval coverage and PIT
q <- function(p) apply(yrep, 2, quantile, probs = p)
cov_tab <- data.frame(
  nominal = c(.50, .80, .95),
  observed = vapply(c(.50, .80, .95), function(a) {
    lo <- q((1 - a) / 2); hi <- q(1 - (1 - a) / 2)
    mean(y >= lo & y <= hi)
  }, numeric(1)))
cat('\nPredictive interval coverage:\n'); print(cov_tab)
write.csv(cov_tab, file.path(out, 'P4_ppc_coverage.csv'), row.names = FALSE)
pit <- colMeans(yrep <= matrix(y, S, n, byrow = TRUE))

png(file.path(out, 'P4_fig_ppc.png'), 1700, 1000, res = 170)
layout(matrix(c(1, 1, 2, 3, 1, 1, 4, 5), 2, byrow = TRUE))
par(mar = c(4, 4, 3, 1))
dens_obs <- density(y)
plot(NA, xlim = c(2, 4.4), ylim = c(0, max(dens_obs$y) * 1.35),
     xlab = 'GPA', ylab = 'Density',
     main = 'Observed GPA vs 100 replicated datasets')
for (s in sample(S, 100)) lines(density(yrep[s, ]), col = rgb(.17, .42, .69, .15))
lines(dens_obs, lwd = 2.5, col = 'black')
abline(v = 4, lty = 2, col = 'firebrick')
legend('topright', c('Observed', 'Replicated', 'GPA cap = 4'),
       col = c('black', rgb(.17, .42, .69), 'firebrick'),
       lwd = c(2.5, 2, 1), lty = c(1, 1, 2), bty = 'n', cex = .8)
for (nm in c('sd', 'min', 'max', 'skewness')) {
  f <- stats[[nm]]; t_rep <- apply(yrep, 1, f)
  hist(t_rep, breaks = 40, col = '#c6dbef', border = 'white',
       main = paste('Statistic:', nm), xlab = '')
  abline(v = f(y), lwd = 2.5)
}
dev.off()

# 4b. Residuals ---------------------------------------------------
fitted_mean <- rowMeans(mu)
res <- y - fitted_mean
sigma_bar <- mean(fit$sigma)
zres <- res / sigma_bar
kurt <- mean((res - mean(res))^4) / mean((res - mean(res))^2)^2 - 3
sw <- shapiro.test(res)
bp <- summary(lm(I(res^2) ~ fitted_mean + zs + zl))$fstatistic
bp_p <- pf(bp[1], bp[2], bp[3], lower.tail = FALSE)
res_tab <- data.frame(
  quantity = c('mean residual', 'residual SD', 'skewness', 'excess kurtosis',
               'Shapiro-Wilk W', 'Shapiro-Wilk p',
               'Spearman |res| vs fitted', 'Breusch-Pagan-type F p',
               'share |std. residual| > 2', 'share |std. residual| > 3',
               'cor(res, study)', 'cor(res, sleep)',
               'PIT: share in lowest/highest 5%'),
  value = c(mean(res), sd(res), skew(res), kurt, unname(sw$statistic), sw$p.value,
            cor(abs(res), fitted_mean, method = 'spearman'), unname(bp_p),
            mean(abs(zres) > 2), mean(abs(zres) > 3),
            cor(res, zs), cor(res, zl), mean(pit < .05 | pit > .95)))
cat('\nResidual diagnostics:\n'); print(format(res_tab, digits = 4))
write.csv(res_tab, file.path(out, 'P4_residual_diagnostics.csv'), row.names = FALSE)

png(file.path(out, 'P4_fig_residuals.png'), 1700, 1050, res = 170)
par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
plot(fitted_mean, res, pch = 16, cex = .4, col = rgb(0, 0, 0, .25),
     xlab = 'Posterior mean fitted GPA', ylab = 'Residual',
     main = 'Residuals vs fitted')
abline(h = 0, col = 'firebrick'); lines(lowess(fitted_mean, res), col = '#2b6cb0', lwd = 2)
plot(zs, res, pch = 16, cex = .4, col = rgb(0, 0, 0, .25),
     xlab = 'Study (standardized)', ylab = 'Residual', main = 'Residuals vs study')
abline(h = 0, col = 'firebrick'); lines(lowess(zs, res), col = '#2b6cb0', lwd = 2)
plot(zl, res, pch = 16, cex = .4, col = rgb(0, 0, 0, .25),
     xlab = 'Sleep (standardized)', ylab = 'Residual', main = 'Residuals vs sleep')
abline(h = 0, col = 'firebrick'); lines(lowess(zl, res), col = '#2b6cb0', lwd = 2)
qqnorm(zres, pch = 16, cex = .4, main = 'Normal Q-Q (standardized residuals)')
qqline(zres, col = 'firebrick', lwd = 2)
hist(zres, breaks = 40, col = '#c6dbef', border = 'white', freq = FALSE,
     main = 'Standardized residuals', xlab = '')
curve(dnorm(x), add = TRUE, col = 'firebrick', lwd = 2)
hist(pit, breaks = 20, col = '#c6dbef', border = 'white', freq = FALSE,
     main = 'Predictive PIT values', xlab = 'PIT'); abline(h = 1, col = 'firebrick', lwd = 2)
dev.off()

# ---------------------------------------------------------------
# 5. LOO-CV comparison of mean structures (all use Prior A style:
#    intercept N(3.116, 0.3^2), other coefficients N(0, 0.15^2),
#    sigma ~ Half-Normal(0.3))
# ---------------------------------------------------------------
stress_ok <- 'Stress_Level' %in% names(d)
Xl <- list(
  M0_intercept_only = matrix(1, n, 1),
  M1_study          = cbind(1, zs),
  M2_sleep          = cbind(1, zl),
  M3_study_sleep    = cbind(1, zs, zl),
  M4_plus_study_sq  = cbind(1, zs, zl, zs^2 - mean(zs^2)),
  M5_plus_interact  = cbind(1, zs, zl, zs * zl)
)
if (stress_ok) {
  Xl$M6_plus_stress <- cbind(1, zs, zl,
                             Moderate = as.numeric(d$Stress_Level == 'Moderate'),
                             High     = as.numeric(d$Stress_Level == 'High'))
}
loo_list <- list(); loo_rows <- list()
for (nm in names(Xl)) {
  X <- Xl[[nm]]; p <- ncol(X)
  f <- if (nm == 'M3_study_sleep') fit else
    exact_posterior(X, y, c(3.116, rep(0, p - 1)), c(.30, rep(.15, p - 1)), .30, S = S)
  Mx <- t(X %*% t(f$beta))
  ll <- -0.5 * log(2 * pi) - log(f$sigma) -
    0.5 * ((matrix(y, S, n, byrow = TRUE) - Mx) / f$sigma)^2
  lo <- loo::loo(ll, r_eff = NA)
  loo_list[[nm]] <- lo
  loo_rows[[nm]] <- c(p_loo = lo$estimates['p_loo', 'Estimate'],
                      max_k = max(loo::pareto_k_values(lo)),
                      n_k_gt_0.7 = sum(loo::pareto_k_values(lo) > 0.7))
}
cmp <- loo::loo_compare(loo_list)
cmp_df <- data.frame(model = rownames(cmp),
                     elpd_diff = cmp[, 'elpd_diff'], se_diff = cmp[, 'se_diff'],
                     elpd_loo = cmp[, 'elpd_loo'], se_elpd = cmp[, 'se_elpd_loo'],
                     do.call(rbind, loo_rows[rownames(cmp)]), row.names = NULL)
cat('\nLOO comparison:\n'); print(format(cmp_df, digits = 4))
write.csv(cmp_df, file.path(out, 'P4_loo_comparison.csv'), row.names = FALSE)

# Posterior of the extra terms (M4, M5, M6) for interpretation
extra <- list()
for (nm in intersect(names(Xl), c('M4_plus_study_sq', 'M5_plus_interact', 'M6_plus_stress'))) {
  X <- Xl[[nm]]; p <- ncol(X)
  f <- exact_posterior(X, y, c(3.116, rep(0, p - 1)), c(.30, rep(.15, p - 1)),
                       .30, S = 24000)
  for (j in 2:p) {
    b <- summ(f$beta[, j])
    extra[[length(extra) + 1]] <- data.frame(
      model = nm, term = c('', 'study', 'sleep', 'extra1', 'extra2')[j],
      mean = b['mean'], lo = b['lo'], hi = b['hi'], row.names = NULL)
  }
}
extra <- do.call(rbind, extra)
extra$term[extra$model == 'M4_plus_study_sq' & extra$term == 'extra1'] <- 'study^2'
extra$term[extra$model == 'M5_plus_interact' & extra$term == 'extra1'] <- 'study x sleep'
extra$term[extra$model == 'M6_plus_stress' & extra$term == 'extra1'] <- 'stress Moderate (vs Low)'
extra$term[extra$model == 'M6_plus_stress' & extra$term == 'extra2'] <- 'stress High (vs Low)'
cat('\nPosterior of coefficients in extended models:\n'); print(format(extra, digits = 4))
write.csv(extra, file.path(out, 'P4_extended_model_coefficients.csv'), row.names = FALSE)

# ---------------------------------------------------------------
# 6. Bounded outcome: how many GPA values sit at the cap?
# ---------------------------------------------------------------
cap <- data.frame(n_at_4 = sum(y >= 4), n_above_3.9 = sum(y > 3.9),
                  rep_share_above_4 = mean(yrep > 4),
                  rep_share_above_3.9 = mean(yrep > 3.9),
                  obs_share_above_3.9 = mean(y > 3.9))
cat('\nCap check:\n'); print(cap)
write.csv(cap, file.path(out, 'P4_cap_check.csv'), row.names = FALSE)
cat('\nAll outputs saved in', out, '\n')
