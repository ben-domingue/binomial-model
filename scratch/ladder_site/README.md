# Binomial shape ladder: adding a model

Live page: https://claude.ai/artifact/T5TeZeTEeY212YLjpoGZi4

The page compares polytomous IRT models against the binomial 2PL on held-out
responses from 150 Item Response Warehouse datasets. Each model is scored with
the IMV (ω_c and ω_t, from the `imv` package, v0.4.0 or later), computed item by
item and then averaged over items. It starts from the binomial 2PL and adds a
dispersion term (ν) and a skew term (λ). Each term is either shared across items
or estimated per item. With item-varying ν and λ the model is the GPCM at K = 4.
The page also shows the GRSM, the cumulative GRSM, the GPCM, the GRM, and versions
with one discrimination shared across items.

This is exploratory work and is not in the paper.

## What's here (paths from `src/`)

| Path | What it is |
|---|---|
| `scratch/ladder_site/index.html` | page source; reads `results.json` |
| `scratch/ladder_site/results.json` | one row per dataset × model: `dataset, K, ni, N, model, imv_c, imv_t` |
| `scratch/ladder_site/export_results.R` | rebuilds `results.json` from the per-dataset caches and `contrib/*.json` |
| `scratch/ladder_site/datasets.txt` | the 150 IRW tables |
| `scratch/ladder_site/baseline/<table>.rds` | Binom 2PL held-out probabilities and the scored-cell mask, per dataset |
| `scratch/ladder_site/ladder_common.R` | holdout, baseline and scoring helpers |
| `scratch/ladder_site/contrib_template.R` | template for adding a model |
| `scratch/ladder_site/contrib/` | contributed results, one JSON file per contribution |
| `scratch/{shape_ladder,grsm_compare,equal_a,grid_fill}.R` | the scripts behind the existing rows; the folders with the same names hold their per-dataset output |

The original fitting scripts read the full prediction files from the paper's
run (`irw/poly_compare_data_imv040/preds/`, about 700 MB). That folder is not
in git, so you can't rerun those scripts from a fresh clone. You don't need them
to add a model: the files in `baseline/` contain everything a new model is
scored against.

## Adding a model

Requirements: R with `mirt`, `irw`, `dplyr`, `jsonlite` and `imv` (≥ 0.4.0).
The `irw` package needs Redivis access to fetch data. Fetched tables are cached
in `~/.cache/irw/v252`.

1. Branch from `shape-ladder-collab`.
2. Copy `scratch/ladder_site/contrib_template.R` to a new file. Replace
   `fit_my_model()` and set the id, label and parameter count. Your function gets
   the training matrix and the held-out cells, and returns an `n_heldout × K`
   matrix of category probabilities. You can use any estimation software you
   like.
3. Check one dataset first:
   `ONLY=2024_online_addiction_bsmas Rscript scratch/ladder_site/<yours>.R`.
   As shipped, the template fits the GPCM and reproduces the page's GPCM
   results, which is a good check that your setup works.
4. Run all 150 datasets. This writes `scratch/ladder_site/contrib/<file>.json`.
5. Open a PR into `shape-ladder-collab` with your script and the JSON file.

After the PR is merged, `Rscript scratch/ladder_site/export_results.R` adds your
rows to `results.json`, with the label and parameter count, and the page lists
the model in the results table and the dot plot.

### Rules that keep results comparable

- **Holdout:** use `ladder_prep()` as is. It reproduces the paper's 20%
  held-out cells exactly. Each dataset uses its own fixed seed, keeps at most
  60 items and at most 5,000 people, and keeps only items with the modal number
  of categories. `ladder_score()` stops with an error if your held-out cells
  don't match the baseline file.
- **Scored cells:** every model is scored on the same held-out cells. These are
  the cells where the Binom 2PL, GPCM and GRM all have predictions, on items that
  show all K categories in training (`full_K()`). If your model leaves some of
  these cells NA, they are dropped from its score and you get a warning, so the
  model is then compared on fewer cells than the others.
- **Training data only:** estimate everything from `train`. The held-out cells
  are NA there.
- **Baseline:** IMV is always measured against the Binom 2PL in `baseline/`.
  Don't refit the baseline.
- **Model ids:** new ids must not match an existing id. `export_results.R` stops
  with an error if one does.

## Model ids already on the page

| id | model |
|---|---|
| `s_cnu`, `s_cnl` | shared ν; shared ν and λ (item a, b) |
| `s_inu`, `s_inu_cl`, `s_inl` | item ν; item ν and shared λ; item ν and λ |
| `cmb_inu` | item dispersion in the CMB form, ν_j · log C(m, k) |
| `grsm`, `grsm_cum` | generalized rating scale, adjacent-category and cumulative |
| `gpcm`, `grm` | from the paper's run |
| `sa_*`, `gpcm_eqa`, `grm_eqa` | the same models with one a shared across items |
