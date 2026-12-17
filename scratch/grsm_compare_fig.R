# Histograms of IMV vs Binom 2PL for GRSM, GPCM, GRM (rows: omega_c, omega_t).
suppressPackageStartupMessages(library(ggplot2))
f <- list.files("scratch/grsm_compare", pattern = "\\.rds$", full.names = TRUE)
f <- f[basename(f) != "results.rds"]
r <- do.call(rbind, lapply(f, readRDS))
r <- r[r$model %in% c("grsm", "gpcm", "grm"), ]
lab <- c(grsm = "GRSM", gpcm = "GPCM", grm = "GRM")
long <- rbind(data.frame(r[, c("dataset", "model")], metric = "omega[c]", v = r$imv_c),
              data.frame(r[, c("dataset", "model")], metric = "omega[t]", v = r$imv_t))
long$model <- factor(lab[long$model], levels = lab)
long <- long[!is.na(long$v), ]
med <- aggregate(v ~ model + metric, long, median)
n   <- aggregate(v ~ model + metric, long, length)
med$txt <- sprintf("median %.3f\nn = %d", med$v, n$v)
p <- ggplot(long, aes(v)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_histogram(binwidth = 0.01, boundary = 0, fill = "#3B6FB6", colour = "white", linewidth = 0.3) +
  geom_vline(data = med, aes(xintercept = v), linetype = "dashed", linewidth = 0.4) +
  geom_text(data = med, aes(x = Inf, y = Inf, label = txt), hjust = 1.05, vjust = 1.3, size = 3) +
  facet_grid(metric ~ model, labeller = labeller(metric = label_parsed), switch = "y") +
  labs(x = "IMV relative to Binom 2PL", y = "Datasets") +
  theme_bw(11) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"), strip.placement = "outside", strip.text.y.left = element_text(angle = 0, size = 13))
ggsave("scratch/grsm_compare/fig_grsm_imv_hist.pdf", p, width = 9, height = 5)
ggsave("scratch/grsm_compare/fig_grsm_imv_hist.png", p, width = 9, height = 5, dpi = 130)
print(med)
