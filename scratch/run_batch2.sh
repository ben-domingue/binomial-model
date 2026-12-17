#!/bin/bash
# Batch 2: the 100 datasets in scratch/batch2_tabs.txt, through all four scratch fits.
# Per-dataset caches land next to batch 1's; summary files are results_batch2_tabs.rds.
cd ~/Dropbox/projects/binomial_model/src
export TABS_FILE=scratch/batch2_tabs.txt N_CORES=${N_CORES:-16}
for f in equal_a grsm_compare shape_ladder grid_fill; do
  echo "=== $f start $(date)"
  Rscript scratch/$f.R > scratch/$f/run_batch2.log 2>&1
  echo "=== $f done $(date): $(ls scratch/$f/*.rds | grep -vc results) caches, failures $(grep -c 'FAILED\|!!' scratch/$f/run_batch2.log || true)"
done
