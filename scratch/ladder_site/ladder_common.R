# scratch/ladder_site/ladder_common.R
#
# Shared helpers for adding a model to the shape-ladder comparison.
# Source from src/:  source("scratch/ladder_site/ladder_common.R")
#
# Reproduces the paper's holdout exactly (same per-dataset seed and
# preprocessing as irw/poly_compare_multi_compute.R and the scratch/*.R fits),
# loads the saved Binom 2PL baseline for the held-out cells, and scores a new
# model's held-out category probabilities against it with imv_by_item().

suppressPackageStartupMessages({ library(dplyr); library(irw) })
source("imv_score.R")
source("irw_fetch_cached.R")

IRW_VERSION <- 252
irw::irw_use_version(version = IRW_VERSION)
IRW_CACHE    <- path.expand(file.path("~/.cache/irw", paste0("v", IRW_VERSION)))
MAX_ITEMS    <- 60L
BASELINE_DIR <- "scratch/ladder_site/baseline"
LADDER_TABS  <- readLines("scratch/ladder_site/datasets.txt")

# Data and holdout for one dataset.
#   train  N x J response matrix (0..K-1), held-out cells set to NA
#   cells  two-column (row, col) index of the held-out cells in train
#   x      held-out responses; item  item name of each held-out cell
ladder_prep <- function(tab) {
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
  list(tab = tab, K = K, ni = ni, N = N, train = train, cells = cells,
       x = rm[cells], item = colnames(rm)[cells[, 2]])
}

# Items that show all K categories in training. The page's comparisons drop the
# other items for every model (rating-scale fits cannot be estimated on them).
full_K <- function(train, K) which(apply(train, 2, function(x) length(unique(na.omit(x))) == K))

# Saved Binom 2PL baseline for the held-out cells, plus `ok`: the cells every
# model on the page is scored on.
ladder_baseline <- function(tab) readRDS(file.path(BASELINE_DIR, paste0(tab, ".rds")))

# Held-out category probabilities from a fitted unidimensional mirt model
# (EAP theta from the training responses). `keep` = columns of train that were fit.
mirt_held_out <- function(mod, train, cells, K, keep = seq_len(ncol(train))) {
  theta <- mirt::fscores(mod, response.pattern = train[, keep, drop = FALSE], method = "EAP")[, 1]
  P <- matrix(NA_real_, nrow(cells), K)
  for (jj in seq_along(keep)) {
    r <- which(cells[, 2] == keep[jj]); if (!length(r)) next
    pr <- mirt::probtrace(mirt::extract.item(mod, jj), matrix(theta[cells[r, 1]], ncol = 1))
    if (ncol(pr) == K) P[r, ] <- pr
  }
  P
}

# Score one model on one dataset. P is an n_heldout x K probability matrix,
# rows in the order of ladder_prep(tab)$cells. Returns one results.json row.
ladder_score <- function(d, P, model) {
  b <- ladder_baseline(d$tab)
  stopifnot(identical(as.integer(d$x), as.integer(b$x)), identical(d$item, b$item),
            nrow(P) == length(b$x), ncol(P) == d$K)
  ok <- b$ok & complete.cases(P)
  if (sum(ok) < sum(b$ok))
    warning(d$tab, ": ", sum(b$ok) - sum(ok), " scored cells have NA probabilities and were dropped")
  v <- imv_by_item(b$x[ok], b$item[ok], b$binom_2pl[ok, , drop = FALSE], P[ok, , drop = FALSE], d$K)
  data.frame(dataset = d$tab, K = d$K, ni = d$ni, N = d$N, model = model,
             imv_c = round(v[["imv_c"]], 5), imv_t = round(v[["imv_t"]], 5))
}

# Write contributed rows to scratch/ladder_site/contrib/<file>.json.
#   models: list of list(id =, label =, params =), one per model id in `rows`.
#   params is the parameter count shown in the table, as text, e.g. "2J + K − 2".
write_contrib <- function(rows, models, file, contributor = "") {
  stopifnot(all(unique(rows$model) %in% vapply(models, `[[`, "", "id")))
  jsonlite::write_json(list(contributor = contributor, models = models, rows = rows),
                       file.path("scratch/ladder_site/contrib", paste0(file, ".json")),
                       auto_unbox = TRUE, pretty = TRUE, digits = NA)
}
