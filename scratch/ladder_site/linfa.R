# scratch/ladder_site/linfa.R
#
# Linear factor analysis, coarsened into categories, for the shape-ladder page.
#
# Model: y_ij = nu_j + lambda_j * eta_i + e_ij, eta ~ N(0, 1), e_ij ~ N(0, psi_j),
# on the 0..K-1 scale that ladder_prep() returns. One factor, item intercepts,
# 3 parameters per item. It is fitted by full-information ML on the training
# cells (held-out cells are missing), using EM. This gives the same estimates as
# lavaan::cfa(..., std.lv = TRUE, meanstructure = TRUE, missing = "ml"), but is
# much faster when nearly every person has their own missing-data pattern, as
# happens with a cell-level holdout.
#
# Held-out cell (i, j): the IRT rows on the page plug the EAP theta from the
# person's training responses into the item's category curve (mirt_held_out()).
# The matching FA prediction plugs in the posterior mean of eta given the
# person's observed training items (the regression factor score) and uses
#   y*_ij ~ N(nu_j + lambda_j * eta_hat_i, psi_j),
# coarsened at k +/- 1/2. Probability below 0 and above K-1 goes into the end
# categories. With these tails, coarsened FA is a normal-ogive GRM with slope
# lambda_j / sqrt(psi_j) and thresholds equally spaced 1 / lambda_j apart.
#
# Run from src/:
#   ONLY=2024_online_addiction_bsmas Rscript scratch/ladder_site/linfa.R   # one dataset
#   N_CORES=8 Rscript scratch/ladder_site/linfa.R                         # all 150
# Options (environment variables):
#   LINFA_TRUNC=1   also write "linfa_trunc": the same fit, with the normal
#                   truncated to [-1/2, K-1/2] and renormalized instead.

source("scratch/ladder_site/ladder_common.R")
suppressPackageStartupMessages(library(parallel))

N_CORES   <- as.integer(Sys.getenv("N_CORES", "4"))
TABS      <- if (nzchar(Sys.getenv("ONLY"))) strsplit(Sys.getenv("ONLY"), ",")[[1]] else LADDER_TABS
DO_TRUNC  <- Sys.getenv("LINFA_TRUNC") == "1"
PSI_FLOOR <- 0.01   # Heywood guard: psi_j >= 1% of item j's training variance

# ── One-factor FA by FIML (EM) ────────────────────────────────────────────────
# Y: N x J numeric matrix, NA = missing. Returns nu, lambda, psi and the
# observed-data log-likelihood. Missing cells are skipped (MAR), so this is the
# FIML fit. psi is held at or above PSI_FLOOR * var(y_j); n_floored counts items
# at the floor in the final iteration.
fa1_fiml <- function(Y, tol = 1e-9, maxit = 10000, psi_floor = PSI_FLOOR) {
  O   <- !is.na(Y); Y0 <- Y; Y0[!O] <- 0
  n_j <- colSums(O)
  v_j <- apply(Y, 2, var, na.rm = TRUE)
  nu  <- colMeans(Y, na.rm = TRUE)
  S   <- cov(Y, use = "pairwise.complete.obs"); S[is.na(S)] <- 0
  e   <- eigen(S, symmetric = TRUE)
  lam <- e$vectors[, 1] * sqrt(max(e$values[1], 1e-6)) * 0.9
  psi <- pmax(v_j - lam^2, psi_floor * v_j)
  ll_old <- -Inf; floored <- rep(FALSE, ncol(Y))
  for (it in seq_len(maxit)) {
    # E-step: eta_i | observed y_i is normal with precision pr_i and mean s_i / pr_i
    R  <- sweep(Y0, 2, nu) * O
    pr <- 1 + as.numeric(O %*% (lam^2 / psi))
    s  <- as.numeric(R %*% (lam / psi))
    m  <- s / pr; v <- 1 / pr
    ll <- -0.5 * sum(rowSums(O) * log(2 * pi) + as.numeric(O %*% log(psi)) + log(pr) +
                     as.numeric((R^2) %*% (1 / psi)) - s^2 / pr)
    if (abs(ll - ll_old) < tol * abs(ll)) break
    ll_old <- ll
    # M-step: per item, regress y on (1, eta) using expected sufficient statistics
    Sm  <- as.numeric(crossprod(O, m)); Smm <- as.numeric(crossprod(O, m^2 + v))
    Sy  <- colSums(Y0); Sym <- as.numeric(crossprod(Y0, m)); Syy <- colSums(Y0^2)
    dt  <- n_j * Smm - Sm^2
    nu  <- (Smm * Sy - Sm * Sym) / dt
    lam <- (n_j * Sym - Sm * Sy) / dt
    psi <- (Syy - 2 * nu * Sy - 2 * lam * Sym + n_j * nu^2 +
            2 * nu * lam * Sm + lam^2 * Smm) / n_j
    floored <- psi < psi_floor * v_j
    psi <- pmax(psi, psi_floor * v_j)
  }
  if (sum(lam) < 0) lam <- -lam   # orientation; predictions do not depend on it
  list(nu = nu, lambda = lam, psi = psi, loglik = ll, iter = it,
       converged = it < maxit, n_floored = sum(floored))
}

# Posterior mean of eta for each person from their observed cells in Y
fa1_scores <- function(fit, Y) {
  O  <- !is.na(Y); R <- sweep(replace(Y, !O, 0), 2, fit$nu) * O
  pr <- 1 + as.numeric(O %*% (fit$lambda^2 / fit$psi))
  as.numeric(R %*% (fit$lambda / fit$psi)) / pr
}

# P(Y = k), k = 0..K-1, from N(mu, sd^2) cut at k +/- 1/2
coarsen_normal <- function(mu, sd, K, tails = c("collapse", "truncate")) {
  tails <- match.arg(tails)
  cuts <- c(-Inf, seq(0.5, K - 1.5, by = 1), Inf)
  if (tails == "truncate") cuts[c(1, K + 1)] <- c(-0.5, K - 0.5)
  Fc <- pnorm(sweep(outer(-mu, cuts, "+"), 1, sd, "/"))
  P  <- pmax(Fc[, -1, drop = FALSE] - Fc[, -(K + 1), drop = FALSE], 1e-12)
  P / rowSums(P)
}

# Fit on the full_K() items (the others are not scored for any model) and
# return held-out category probabilities, one matrix per tail rule.
fit_linfa <- function(train, cells, K) {
  keep <- full_K(train, K)
  Y    <- train[, keep, drop = FALSE] * 1.0
  fit  <- fa1_fiml(Y)
  eta  <- fa1_scores(fit, Y)
  out  <- list(collapse = matrix(NA_real_, nrow(cells), K))
  if (DO_TRUNC) out$truncate <- out$collapse
  for (jj in seq_along(keep)) {
    r <- which(cells[, 2] == keep[jj]); if (!length(r)) next
    mu <- fit$nu[jj] + fit$lambda[jj] * eta[cells[r, 1]]
    sd <- rep(sqrt(fit$psi[jj]), length(r))
    for (tl in names(out)) out[[tl]][r, ] <- coarsen_normal(mu, sd, K, tl)
  }
  attr(out, "fit") <- fit
  out
}

one <- function(tab) {
  d   <- ladder_prep(tab)
  P   <- fit_linfa(d$train, d$cells, d$K)
  fit <- attr(P, "fit")
  message(tab, ": EM iterations ", fit$iter, if (!fit$converged) " (NOT CONVERGED)",
          if (fit$n_floored) paste0(", ", fit$n_floored, " item(s) at the psi floor"))
  rows <- ladder_score(d, P$collapse, "linfa")
  if (DO_TRUNC) rows <- rbind(rows, ladder_score(d, P$truncate, "linfa_trunc"))
  rows$em_iter <- fit$iter; rows$n_floored <- fit$n_floored; rows$converged <- fit$converged
  rows
}

rows <- mclapply(TABS, function(t) tryCatch(one(t), error = function(e) {
  message("!! ", t, ": ", conditionMessage(e)); NULL }), mc.cores = N_CORES, mc.preschedule = FALSE)
rows <- do.call(rbind, rows)
for (m in unique(rows$model)) {
  rr <- rows[rows$model == m, ]
  message(m, ": scored ", nrow(rr), " of ", length(TABS), " datasets; median ω_c ",
          round(median(rr$imv_c), 4), ", ω_t ", round(median(rr$imv_t), 4))
}
message("not converged: ", sum(!rows$converged[rows$model == "linfa"]),
        "; datasets with an item at the psi floor: ", sum(rows$n_floored[rows$model == "linfa"] > 0))

if (!nzchar(Sys.getenv("ONLY"))) {
  models <- list(list(id = "linfa", label = "Linear FA (coarsened)", params = "3J"))
  if (DO_TRUNC) models <- c(models, list(list(id = "linfa_trunc",
                            label = "Linear FA (coarsened, truncated tails)", params = "3J")))
  write_contrib(rows[, c("dataset", "K", "ni", "N", "model", "imv_c", "imv_t")],
                models, "linfa", "Sanford Student")
}
