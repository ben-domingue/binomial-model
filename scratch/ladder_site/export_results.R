# Merge GRSM-compare results and the per-dataset shape-ladder caches into the page's results.json.
# Run from ~/Dropbox/projects/binomial_model/src
out <- "scratch/ladder_site/results.json"
gc_f <- list.files("scratch/grsm_compare", pattern = "\\.rds$", full.names = TRUE)
g <- do.call(rbind, lapply(gc_f[!grepl("/results", gc_f)], readRDS))
g <- g[g$model != "binom_2pl", c("dataset", "K", "ni", "N", "model", "imv_c", "imv_t")]
fs <- setdiff(list.files("scratch/shape_ladder", pattern = "\\.rds$", full.names = TRUE),
              grep("/results", list.files("scratch/shape_ladder", full.names = TRUE), value = TRUE))
s <- do.call(rbind, lapply(fs, function(f) readRDS(f)$res))
s <- s[grepl("^s_", s$model), c("dataset", "K", "ni", "N", "model", "imv_c", "imv_t")]
ea <- setdiff(list.files("scratch/equal_a", pattern = "\\.rds$", full.names = TRUE), grep("/results", list.files("scratch/equal_a", full.names = TRUE), value = TRUE))
e <- if (length(ea)) do.call(rbind, lapply(ea, readRDS)) else NULL
if (!is.null(e)) e <- e[e$model %in% c("grm_eqa", "gpcm_eqa"), c("dataset", "K", "ni", "N", "model", "imv_c", "imv_t")]
gf <- setdiff(list.files("scratch/grid_fill", pattern = "\\.rds$", full.names = TRUE), grep("/results", list.files("scratch/grid_fill", full.names = TRUE), value = TRUE))
gfr <- if (length(gf)) do.call(rbind, lapply(gf, readRDS))[, c("dataset", "K", "ni", "N", "model", "imv_c", "imv_t")] else NULL
r <- rbind(g, s, e, gfr)
r$imv_c <- round(r$imv_c, 5); r$imv_t <- round(r$imv_t, 5)
l <- sprintf('{"dataset":"%s","K":%d,"ni":%d,"N":%d,"model":"%s","imv_c":%s,"imv_t":%s}',
             r$dataset, as.integer(r$K), as.integer(r$ni), as.integer(r$N), r$model, r$imv_c, r$imv_t)
writeLines(c("[", paste0(l, c(rep(",", length(l) - 1), "")), "]"), out)
done <- unique(s$dataset)
cat("ladder datasets:", length(done), "\n")
# summary on the completed subset, all models on the same datasets
sub <- r[r$dataset %in% done & (is.null(e) | r$dataset %in% e$dataset), ]
agg <- aggregate(cbind(imv_c, imv_t) ~ model, sub, median)
agg$pos_c <- tapply(sub$imv_c > 0, sub$model, mean)[agg$model]
print(agg[order(agg$imv_c), ], digits = 3)
print(unique(sub[, c("dataset", "K", "ni")]))
