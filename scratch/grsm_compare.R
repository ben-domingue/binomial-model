# scratch/grsm_compare.R  (2026-12-01)
#
# Generalized rating scale model (GRSM; Muraki 1992, PARSCALE's GPCM with a
# common step structure) on a random sample of 50 of the paper's empirical
# datasets, compared with Binom 2PL, GPCM and GRM.
#
#   GRSM (adjacent):  log P(k)/P(k-1) = a_j (theta - b_k + c_j), steps b_k shared
#                     across items. mirt itemtype "rsm" with a_j freed and the
#                     latent variance fixed at 1.
#   GRSM (cumulative, bonus): mirt itemtype "grsm", Muraki's (1990) graded rating
#                     scale, the cumulative analogue.
#
# The holdout split is reproduced exactly as in irw/poly_compare_multi_compute.R
# (same per-dataset seed and preprocessing), and checked against the saved held-out
# responses in irw/poly_compare_data_imv040/preds/. Binom 2PL, GPCM and GRM
# probabilities come from those saved files (no refit).
#
# Usage (from src/): N_CORES=10 Rscript scratch/grsm_compare.R

suppressPackageStartupMessages({ library(mirt); library(dplyr); library(irw); library(parallel) })
source("imv_score.R")
source("irw_fetch_cached.R")
IRW_VERSION <- 252
irw::irw_use_version(version = IRW_VERSION)
IRW_CACHE <- path.expand(file.path("~/.cache/irw", paste0("v", IRW_VERSION)))
pred_dir  <- "irw/poly_compare_data_imv040/preds"
out_dir   <- "scratch/grsm_compare"
dir.create(out_dir, showWarnings = FALSE)
MAX_ITEMS <- 60L
N_CORES   <- as.integer(Sys.getenv("N_CORES", "8"))

all_tabs <- sub("^pred_(.*)\\.rds$", "\\1", list.files(pred_dir, pattern = "^pred_"))
set.seed(20261201)
tabs <- sort(sample(all_tabs, 50))
TABS_FILE <- Sys.getenv("TABS_FILE", "")   # optional: file with one dataset per line (batch 2)
if (nzchar(TABS_FILE)) tabs <- readLines(TABS_FILE)
RES_FILE <- if (nzchar(TABS_FILE)) paste0("results_", tools::file_path_sans_ext(basename(TABS_FILE)), ".rds") else "results.rds"

# Same preprocessing as process_one() in poly_compare_multi_compute.R (the
# MIN_N / MIN_ITEMS / K checks are skipped: every dataset here already passed them).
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

# Rating-scale blocks need every item to show all K categories in training. Items
# that do not are left out of the fit; their held-out cells get NA and drop out of
# the comparison for every model (as GPCM/GRM already skip such items).
full_K <- function(train, K) which(apply(train, 2, function(x) length(unique(na.omit(x))) == K))

held_out_probs <- function(mod, train, cells, K, keep = seq_len(ncol(train))) {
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

fit_grsm_adj <- function(train) {
  v <- mirt(train, 1, itemtype = "rsm", pars = "values")
  v$est[v$name == "a1"] <- TRUE
  v$value[v$name == "COV_11"] <- 1; v$est[v$name == "COV_11"] <- FALSE
  mirt(train, 1, itemtype = "rsm", pars = v, verbose = FALSE,
       technical = list(NCYCLES = 2000))
}
fit_grsm_cum <- function(train)
  mirt(train, 1, itemtype = "grsm", verbose = FALSE, technical = list(NCYCLES = 2000))

one <- function(tab) {
  cache <- file.path(out_dir, paste0(tab, ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  t0 <- Sys.time()
  sv <- readRDS(file.path(pred_dir, paste0("pred_", tab, ".rds")))
  d  <- prep(tab)
  same <- length(d$x) == length(sv$x) && all(d$x == sv$x) && all(d$item == sv$item) &&
          all(d$cells[, 1] == sv$person)
  if (!same) { message("!! ", tab, ": holdout does not match saved preds"); return(NULL) }
  probs <- sv$probs[c("binom_2pl", "gpcm", "grm")]
  fits <- list(grsm = fit_grsm_adj, grsm_cum = fit_grsm_cum)
  for (nm in names(fits)) {
    keep <- full_K(d$train, d$K)
    m <- tryCatch(fits[[nm]](d$train[, keep, drop = FALSE]), error = function(e) { message("  ", tab, " ", nm, " FAILED: ", conditionMessage(e)); NULL })
    probs[[nm]] <- if (is.null(m)) NULL else
      tryCatch(held_out_probs(m, d$train, d$cells, d$K, keep), error = function(e) NULL)
    if (!is.null(m)) attr(probs[[nm]], "converged") <- extract.mirt(m, "converged")
  }
  # Score every model on the same cells (all models have probabilities there).
  ok <- Reduce(`&`, lapply(probs, complete.cases))
  item_n <- table(sv$item[ok])
  res <- do.call(rbind, lapply(setdiff(names(probs), "binom_2pl"), function(nm) {
    v <- imv_by_item(d$x[ok], sv$item[ok], probs$binom_2pl[ok, , drop = FALSE],
                     probs[[nm]][ok, , drop = FALSE], d$K)
    vp <- imv_by_item(d$x[ok], sv$item[ok], sv$P_prev[ok, , drop = FALSE],
                      probs[[nm]][ok, , drop = FALSE], d$K)
    data.frame(dataset = tab, K = d$K, ni = d$ni, N = d$N, n_test = sum(ok),
               model = nm, imv_c = v[["imv_c"]], imv_t = v[["imv_t"]],
               prev_imv_c = vp[["imv_c"]], prev_imv_t = vp[["imv_t"]],
               converged = if (is.null(attr(probs[[nm]], "converged"))) NA else attr(probs[[nm]], "converged"))
  }))
  vp <- imv_by_item(d$x[ok], sv$item[ok], sv$P_prev[ok, , drop = FALSE],
                    probs$binom_2pl[ok, , drop = FALSE], d$K)
  res <- rbind(res, data.frame(dataset = tab, K = d$K, ni = d$ni, N = d$N, n_test = sum(ok),
                               model = "binom_2pl", imv_c = 0, imv_t = 0,
                               prev_imv_c = vp[["imv_c"]], prev_imv_t = vp[["imv_t"]], converged = NA))
  message(sprintf("%s  K=%d ni=%d N=%d  %.0fs", tab, d$K, d$ni, d$N,
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  saveRDS(res, cache)
  res
}

out <- mclapply(tabs, function(t) tryCatch(one(t), error = function(e) {
  message("!! ", t, ": ", conditionMessage(e)); NULL }), mc.cores = N_CORES, mc.preschedule = FALSE)
res <- do.call(rbind, out)
saveRDS(res, file.path(out_dir, RES_FILE))
message("\nDone: ", length(unique(res$dataset)), " of ", length(tabs), " datasets")
