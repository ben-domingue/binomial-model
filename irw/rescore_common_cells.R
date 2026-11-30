# irw/rescore_common_cells.R
#
# Rescores the saved empirical results so that every model is evaluated on the
# same held-out cells. No model is refit: everything comes from the held-out
# predictions saved in <out_dir>/preds/.
#
# Why (found 2026-11-27): when an item's training split lacked one of its
# categories, mirt returned fewer than K category probabilities and
# predict_rescaled() skipped the item. Its held-out cells then
#   * had no probabilities (excluded from every IMV via complete.cases),
#   * kept a predicted score of 0 in the RMSE of the mirt models in some
#     datasets (pred was initialised with numeric()), and
#   * were still scored for the NP spline (RMSE and IMV vs prevalence).
# This affected 278 of 7,986 items in 89 of 434 datasets (0.3% of cells).
#
# This script recomputes, on the cells where every mirt model has
# probabilities:
#   * RMSE for every model, including the NP spline;
#   * the NP spline's IMV against prevalence (other models already used
#     exactly these cells, as did all pairwise IMVs).
# Originals are copied to <out_dir>/pre_rescore/ before being overwritten.
# poly_compare_multi_compute.R was fixed the same day, so a fresh run gives
# the same values directly.
#
# Usage (from src/): Rscript irw/rescore_common_cells.R

source("imv_score.R")
out_dir <- Sys.getenv("EMP_OUT_DIR", "irw/poly_compare_data_imv040")
bak_dir <- file.path(out_dir, "pre_rescore")
dir.create(bak_dir, showWarnings = FALSE)

label <- c(pcm = "PCM", gpcm = "GPCM", grm = "GRM", tutz = "Tutz",
           binom_1pl = "Binom 1PL (logit)", binom_2pl = "Binom 2PL (logit)",
           binom_1pl_cll = "Binom 1PL (cloglog)", np_spline = "NP spline")

n_changed <- 0L
for (pf in list.files(file.path(out_dir, "preds"), full.names = TRUE)) {
  p  <- readRDS(pf)
  mf <- file.path(out_dir, paste0("multi_", p$tab, ".rds"))
  m  <- readRDS(mf)
  K  <- p$K
  y  <- p$x / (K - 1L)

  mirt_models <- setdiff(names(p$probs), "np_spline")
  mirt_models <- mirt_models[!vapply(p$probs[mirt_models], is.null, logical(1))]
  common <- Reduce(`&`, lapply(p$probs[mirt_models], complete.cases))
  if (all(common)) next

  if (!file.exists(file.path(bak_dir, basename(mf))))
    file.copy(mf, file.path(bak_dir, basename(mf)))

  for (k in names(p$probs)) {
    P <- p$probs[[k]]
    if (is.null(P)) next
    pred <- as.numeric(P[common, , drop = FALSE] %*% (0:(K - 1L))) / (K - 1L)
    m$rmse$rmse[m$rmse$model == label[[k]]] <- round(sqrt(mean((pred - y[common])^2)), 4)
  }

  if (!is.null(p$probs$np_spline) && any(m$imv$model == "NP spline")) {
    v <- imv_by_item(p$x[common], p$item[common], p$P_prev[common, , drop = FALSE],
                     p$probs$np_spline[common, , drop = FALSE], K)
    i <- m$imv$model == "NP spline"
    m$imv$imv_c[i] <- round(v[["imv_c"]], 4)
    m$imv$imv_t[i] <- round(v[["imv_t"]], 4)
  }

  saveRDS(m, mf)
  n_changed <- n_changed + 1L
}
message("Rescored ", n_changed, " datasets; originals in ", bak_dir)
