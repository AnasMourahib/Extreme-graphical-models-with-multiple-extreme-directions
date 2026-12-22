#!/bin/bash
# All figures and tables of the case study from the stored results (a few minutes).
# Run from the root of the repository:  bash case_study/plots/make_figures.sh
# Output: case_study/figures/
set -e
export LC_ALL=${LC_ALL:-C.UTF-8}   # UTF-8 locale, so that "Hüsler" is drawn correctly
for f in trees choice_ktree chi_pairs choice_kpair forest_bootstrap extreme_directions footprints footprints_other_trees; do
  echo "== $f"; Rscript case_study/plots/$f.R
done
