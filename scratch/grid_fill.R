# scratch/grid_fill.R  (2026-12-02)
#
# Fills the slope x shape grid on the same 50 datasets as scratch/shape_ladder.R:
# every shape rung refit with ONE discrimination shared across items (latent
# variance 1), plus a CMB check of the item-dispersion rung.
#
#   sa_binom    shared a, binomial steps
#   sa_cnu      shared a, shared nu
#   sa_cnl      shared a, shared nu, lam
#   sa_grsm     shared a, all steps shared (mirt "rsm", a1 equal across items)
#   sa_inu      shared a, item nu
#   sa_inu_cl   shared a, item nu, shared lam
#   sa_inl      shared a, item nu, lam
#   cmb_inu     item a, item CMB dispersion: log-weights nu_j * lchoose(m, k)
# (shared-a GPCM is in scratch/equal_a as gpcm_eqa.)
# Also stores logLik, AIC, BIC and the number of estimated parameters per fit.
#
# Usage (from src/): N_CORES=7 Rscript scratch/grid_fill.R

suppressPackageStartupMessages({ library(mirt); library(dplyr); library(irw); library(parallel) })
source("imv_score.R")
source("irw_fetch_cached.R")
IRW_VERSION <- 252
irw::irw_use_version(version = IRW_VERSION)
IRW_CACHE <- path.expand(file.path("~/.cache/irw", paste0("v", IRW_VERSION)))
pred_dir  <- "irw/poly_compare_data_imv040/preds"
out_dir   <- "scratch/grid_fill"
dir.create(out_dir, showWarnings = FALSE)
MAX_ITEMS <- 60L
N_CORES   <- as.integer(Sys.getenv("N_CORES", "7"))
ONLY      <- Sys.getenv("ONLY", "")
all_tabs <- sub("^pred_(.*)\\.rds$", "\\1", list.files(pred_dir, pattern = "^pred_"))
set.seed(20261201)
tabs <- sort(sample(all_tabs, 50))
TABS_FILE <- Sys.getenv("TABS_FILE", "")   # optional: file with one dataset per line (batch 2)
if (nzchar(TABS_FILE)) tabs <- readLines(TABS_FILE)
RES_FILE <- if (nzchar(TABS_FILE)) paste0("results_", tools::file_path_sans_ext(basename(TABS_FILE)), ".rds") else "results.rds"
if (nzchar(ONLY)) tabs <- ONLY

# ---- preprocessing and holdout: identical to grsm_compare.R ----------------
prep <- function(tab) {
  set.seed(sum(utf8ToInt(tab) * seq_along(utf8ToInt(tab))) %% .Machine$integer.max)
  df <- irw_fetch_cached(tab, cache_dir = IRW_CACHE)
  df$resp0 <- df$resp - min(df$resp, na.rm = TRUE)
  rw <- irw_long2resp(df %>% select(-resp) %>% rename(resp = resp0))
  rm <- as.matrix(rw[, setdiff(names(rw), "id")])
  rm <- rm[, apply(rm, 2, function(x) length(unique(na.omit(x))) >= 2), drop = FALSE]
  item_K <- apply(rm, 2, function(x) length(unique(na.omit(x))))
  K <- as.integer(names(sort(table(item_K), decreasing = TRUE))[1])
  rm <- rm[, item_K == K, drop = FALSE]
  ni <- ncol(rm); N <- nrow(rm)
  if (ni > MAX_ITEMS) { rm <- rm[, sample(ni, MAX_ITEMS), drop = FALSE]; ni <- MAX_ITEMS }
  if (N > 5000) { rm <- rm[sample(N, 5000), ]; N <- 5000L }
  rm[] <- apply(rm, 2, function(x) match(x, sort(unique(na.omit(x)))) - 1L)
  nm <- which(!is.na(rm), arr.ind = TRUE)
  hold <- sample(nrow(nm), floor(0.2 * nrow(nm)))
  train <- rm; train[nm[hold, , drop = FALSE]] <- NA
  cells <- nm[hold, , drop = FALSE]
  list(K = K, ni = ni, N = N, train = train, cells = cells, x = rm[cells],
       item = colnames(rm)[cells[, 2]])
}
full_K <- function(train, K) which(apply(train, 2, function(x) length(unique(na.omit(x))) == K))

held_out_probs <- function(mod, train, cells, K, keep) {
  theta <- fscores(mod, response.pattern = train[, keep, drop = FALSE], method = "EAP")[, 1]
  P <- matrix(NA_real_, nrow(cells), K)
  for (jj in seq_along(keep)) {
    j <- keep[jj]
    r <- which(cells[, 2] == j); if (!length(r)) next
    pr <- probtrace(extract.item(mod, jj), matrix(theta[cells[r, 1]], ncol = 1))
    if (ncol(pr) == K) P[r, ] <- pr
  }
  P
}

# ---- binomial-plus-shape item ----------------------------------------------
shape_contrasts <- function(ncat) {
  m <- ncat - 1L
  Q <- matrix(0, ncat, 2)
  pp <- stats::poly(0:m, degree = min(3L, m))
  Q[, 1] <- pp[, 2]
  if (m >= 3) Q[, 2] <- pp[, 3]
  Q
}
QC <- lapply(1:12, function(nc) if (nc >= 3) shape_contrasts(nc) else NULL)

shape_P <- function(par, Theta, ncat) {
  m <- ncat - 1L; k <- 0:m
  Q <- QC[[ncat]]
  lw <- lchoose(m, k) + par[3] * Q[, 1] + par[4] * Q[, 2]
  z <- outer(par[1] * Theta[, 1] - par[2], k) + rep(lw, each = nrow(Theta))
  z <- z - apply(z, 1, max)
  e <- exp(z)
  P <- e / rowSums(e)
  pmax(P, 1e-12)
}
binom_shape <- createItem("binom_shape",
  par = c(a = 1, b = 0, nu = 0, lam = 0), est = c(TRUE, TRUE, TRUE, TRUE),
  P = shape_P, lbound = c(-Inf, -Inf, -15, -15), ubound = c(Inf, Inf, 15, 15))

binom_cmb <- createItem("binom_cmb",
  par = c(a = 1, b = 0, nu = 1), est = c(TRUE, TRUE, TRUE),
  P = function(par, Theta, ncat) {
    m <- ncat - 1L; k <- 0:m
    lw <- par[3] * lchoose(m, k)
    z <- outer(par[1] * Theta[, 1] - par[2], k) + rep(lw, each = nrow(Theta))
    z <- z - apply(z, 1, max); e <- exp(z); pmax(e / rowSums(e), 1e-12)
  }, lbound = c(-Inf, -Inf, 0), ubound = c(Inf, Inf, 20))

RUNGS <- list(
  sa_binom  = c(nu = "zero",   lam = "zero"),
  sa_cnu    = c(nu = "common", lam = "zero"),
  sa_cnl    = c(nu = "common", lam = "common"),
  sa_inu    = c(nu = "item",   lam = "zero"),
  sa_inu_cl = c(nu = "item",   lam = "common"),
  sa_inl    = c(nu = "item",   lam = "item")
)

fit_shape_sa <- function(train, K, spec) {
  ni <- ncol(train)
  v <- mirt(train, 1, itemtype = rep("binom_shape", ni),
            customItems = list(binom_shape = binom_shape), pars = "values")
  constrain <- list(v$parnum[v$name == "a"])
  for (p in c("nu", "lam")) {
    mode <- spec[[p]]
    if (p == "lam" && K == 3) mode <- "zero"
    idx <- which(v$name == p)
    if (mode == "zero") { v$value[idx] <- 0; v$est[idx] <- FALSE }
    if (mode == "common" && length(idx) > 1) constrain[[length(constrain) + 1]] <- v$parnum[idx]
  }
  mirt(train, 1, itemtype = rep("binom_shape", ni),
       customItems = list(binom_shape = binom_shape), pars = v, constrain = constrain,
       verbose = FALSE, technical = list(NCYCLES = 2000))
}
fit_grsm_sa <- function(train) {
  v <- mirt(train, 1, itemtype = "rsm", pars = "values")
  v$est[v$name == "a1"] <- TRUE
  v$value[v$name == "COV_11"] <- 1; v$est[v$name == "COV_11"] <- FALSE
  mirt(train, 1, itemtype = "rsm", pars = v, constrain = list(v$parnum[v$name == "a1"]),
       verbose = FALSE, technical = list(NCYCLES = 2000))
}
fit_cmb <- function(train) {
  ni <- ncol(train)
  mirt(train, 1, itemtype = rep("binom_cmb", ni), customItems = list(binom_cmb = binom_cmb),
       verbose = FALSE, technical = list(NCYCLES = 2000))
}

one <- function(tab) {
  cache <- file.path(out_dir, paste0(tab, ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  t0 <- Sys.time()
  sv <- readRDS(file.path(pred_dir, paste0("pred_", tab, ".rds")))
  d  <- prep(tab)
  same <- length(d$x) == length(sv$x) && all(d$x == sv$x) && all(d$item == sv$item) &&
          all(d$cells[, 1] == sv$person)
  if (!same) { message("!! ", tab, ": holdout does not match saved preds"); return(NULL) }
  keep <- full_K(d$train, d$K)
  tr <- d$train[, keep, drop = FALSE]
  fitters <- c(lapply(RUNGS, function(sp) function(x) fit_shape_sa(x, d$K, sp)),
               list(sa_grsm = fit_grsm_sa, cmb_inu = fit_cmb))
  probs <- sv$probs["binom_2pl"]; info <- list()
  for (nm in names(fitters)) {
    m <- tryCatch(fitters[[nm]](tr),
                  error = function(e) { message("  ", tab, " ", nm, " FAILED: ", conditionMessage(e)); NULL })
    if (is.null(m)) next
    info[[nm]] <- c(converged = extract.mirt(m, "converged"), logLik = extract.mirt(m, "logLik"),
                    AIC = extract.mirt(m, "AIC"), BIC = extract.mirt(m, "BIC"), npar = extract.mirt(m, "nest"))
    probs[[nm]] <- tryCatch(held_out_probs(m, d$train, d$cells, d$K, keep), error = function(e) NULL)
  }
  # score on the same cell set as the other scratch runs: binom_2pl/gpcm/grm cells
  # with complete probabilities, minus items dropped from the rating-scale fits
  base_ok <- Reduce(`&`, lapply(sv$probs[c("binom_2pl", "gpcm", "grm")], complete.cases))
  ok <- base_ok & Reduce(`&`, lapply(probs, complete.cases))
  res <- do.call(rbind, lapply(setdiff(names(probs), "binom_2pl"), function(nm) {
    v <- imv_by_item(d$x[ok], sv$item[ok], probs$binom_2pl[ok, , drop = FALSE],
                     probs[[nm]][ok, , drop = FALSE], d$K)
    data.frame(dataset = tab, K = d$K, ni = d$ni, N = d$N, n_test = sum(ok),
               model = nm, imv_c = v[["imv_c"]], imv_t = v[["imv_t"]], t(info[[nm]]))
  }))
  message(sprintf("%s  K=%d ni=%d N=%d  %.0fs", tab, d$K, d$ni, d$N,
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  saveRDS(res, cache)
  res
}

out <- mclapply(tabs, function(t) tryCatch(one(t), error = function(e) {
  message("!! ", t, ": ", conditionMessage(e)); NULL }), mc.cores = N_CORES, mc.preschedule = FALSE)
res <- do.call(rbind, out)
if (!nzchar(ONLY)) saveRDS(res, file.path(out_dir, RES_FILE))
message("\nDone: ", length(unique(res$dataset)), " of ", length(tabs), " datasets")
