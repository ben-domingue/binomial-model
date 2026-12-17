# scratch/equal_a.R  (2026-12-01)
#
# GRM and GPCM with one discrimination shared across items (a_j = a, latent
# variance fixed at 1), on the same 50 datasets, holdout and scoring as
# scratch/grsm_compare.R and scratch/shape_ladder.R. Shared a is a mirt equality
# constraint on a1. Same item exclusion as the rating-scale fits (items missing a
# training category dropped) so cells line up with the other scratch comparisons.
#
# Usage (from src/): N_CORES=6 Rscript scratch/equal_a.R

suppressPackageStartupMessages({ library(mirt); library(dplyr); library(irw); library(parallel) })
source("imv_score.R")
source("irw_fetch_cached.R")
IRW_VERSION <- 252
irw::irw_use_version(version = IRW_VERSION)
IRW_CACHE <- path.expand(file.path("~/.cache/irw", paste0("v", IRW_VERSION)))
pred_dir  <- "irw/poly_compare_data_imv040/preds"
out_dir   <- "scratch/equal_a"
dir.create(out_dir, showWarnings = FALSE)
MAX_ITEMS <- 60L
N_CORES   <- as.integer(Sys.getenv("N_CORES", "6"))
all_tabs <- sub("^pred_(.*)\\.rds$", "\\1", list.files(pred_dir, pattern = "^pred_"))
set.seed(20261201)
tabs <- sort(sample(all_tabs, 50))
TABS_FILE <- Sys.getenv("TABS_FILE", "")   # optional: file with one dataset per line (batch 2)
if (nzchar(TABS_FILE)) tabs <- readLines(TABS_FILE)
RES_FILE <- if (nzchar(TABS_FILE)) paste0("results_", tools::file_path_sans_ext(basename(TABS_FILE)), ".rds") else "results.rds"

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

fit_eq <- function(train, type) {
  v <- mirt(train, 1, itemtype = type, pars = "values")
  mirt(train, 1, itemtype = type, pars = v, constrain = list(v$parnum[v$name == "a1"]),
       verbose = FALSE, technical = list(NCYCLES = 2000))
}

one <- function(tab) {
  cache <- file.path(out_dir, paste0(tab, ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  sv <- readRDS(file.path(pred_dir, paste0("pred_", tab, ".rds")))
  d  <- prep(tab)
  same <- length(d$x) == length(sv$x) && all(d$x == sv$x) && all(d$item == sv$item) &&
          all(d$cells[, 1] == sv$person)
  if (!same) { message("!! ", tab, ": holdout does not match saved preds"); return(NULL) }
  keep <- full_K(d$train, d$K)
  tr <- d$train[, keep, drop = FALSE]
  probs <- sv$probs[c("binom_2pl", "gpcm", "grm")]
  conv <- c(); aval <- c()
  for (nm in c("grm_eqa", "gpcm_eqa")) {
    m <- tryCatch(fit_eq(tr, if (nm == "grm_eqa") "graded" else "gpcm"),
                  error = function(e) { message("  ", tab, " ", nm, " FAILED: ", conditionMessage(e)); NULL })
    if (is.null(m)) next
    conv[nm] <- extract.mirt(m, "converged")
    aval[nm] <- coef(m, simplify = TRUE)$items[1, "a1"]
    probs[[nm]] <- tryCatch(held_out_probs(m, d$train, d$cells, d$K, keep), error = function(e) NULL)
  }
  ok <- Reduce(`&`, lapply(probs, complete.cases))
  res <- do.call(rbind, lapply(setdiff(names(probs), "binom_2pl"), function(nm) {
    v <- imv_by_item(d$x[ok], sv$item[ok], probs$binom_2pl[ok, , drop = FALSE],
                     probs[[nm]][ok, , drop = FALSE], d$K)
    data.frame(dataset = tab, K = d$K, ni = d$ni, N = d$N, n_test = sum(ok),
               model = nm, imv_c = v[["imv_c"]], imv_t = v[["imv_t"]],
               converged = if (nm %in% names(conv)) conv[[nm]] else NA,
               a_shared = if (nm %in% names(aval)) aval[[nm]] else NA)
  }))
  message(tab, " done")
  saveRDS(res, cache)
  res
}

out <- mclapply(tabs, function(t) tryCatch(one(t), error = function(e) {
  message("!! ", t, ": ", conditionMessage(e)); NULL }), mc.cores = N_CORES, mc.preschedule = FALSE)
res <- do.call(rbind, out)
saveRDS(res, file.path(out_dir, RES_FILE))
message("\nDone: ", length(unique(res$dataset)), " of ", length(tabs), " datasets")
