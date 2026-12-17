# scratch/ladder_site/contrib_template.R
#
# Template for adding a model to the shape-ladder page. Copy it to a file of
# your own, replace fit_my_model(), set MY_ID / MY_LABEL / MY_PARAMS, and run
# from src/:
#
#   N_CORES=8 Rscript scratch/ladder_site/my_model.R
#
# It fits your model on the training cells of each of the 150 datasets, predicts
# the held-out cells, scores them against the Binom 2PL baseline on the same
# cells as every other model on the page, and writes
# scratch/ladder_site/contrib/<MY_FILE>.json. Commit that file in a PR.
#
# As shipped it fits mirt's GPCM, so a first run should reproduce the page's
# "gpcm" row (median ω_c ≈ .031, ω_t ≈ .012) apart from tiny optimizer noise.

source("scratch/ladder_site/ladder_common.R")
suppressPackageStartupMessages({ library(mirt); library(parallel) })

MY_ID     <- "my_gpcm"                 # short id, letters/digits/underscores, not already on the page
MY_LABEL  <- "GPCM (template check)"   # name shown on the page
MY_PARAMS <- "KJ"                      # parameter count shown in the table, as text
MY_FILE   <- "template_check"          # output file name (no extension)
CONTRIB   <- "your name"
N_CORES   <- as.integer(Sys.getenv("N_CORES", "4"))
TABS      <- if (nzchar(Sys.getenv("ONLY"))) Sys.getenv("ONLY") else LADDER_TABS

# Fit your model to `train` (N x J, responses 0..K-1, NA = missing or held out)
# and return an n_heldout x K matrix of category probabilities for `cells`.
# Fit only the full_K() items: the others are not scored for any model.
fit_my_model <- function(train, cells, K) {
  keep <- full_K(train, K)
  mod <- mirt(train[, keep, drop = FALSE], 1, itemtype = "gpcm", verbose = FALSE,
              technical = list(NCYCLES = 2000))
  mirt_held_out(mod, train, cells, K, keep)
}

one <- function(tab) {
  d <- ladder_prep(tab)
  P <- fit_my_model(d$train, d$cells, d$K)
  ladder_score(d, P, MY_ID)
}

rows <- mclapply(TABS, function(t) tryCatch(one(t), error = function(e) {
  message("!! ", t, ": ", conditionMessage(e)); NULL }), mc.cores = N_CORES, mc.preschedule = FALSE)
rows <- do.call(rbind, rows)
message("scored ", nrow(rows), " of ", length(TABS), " datasets; median ω_c ",
        round(median(rows$imv_c), 4), ", ω_t ", round(median(rows$imv_t), 4))

if (!nzchar(Sys.getenv("ONLY")))
  write_contrib(rows, list(list(id = MY_ID, label = MY_LABEL, params = MY_PARAMS)),
                MY_FILE, CONTRIB)
