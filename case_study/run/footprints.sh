#!/bin/bash
# Probabilities of the footprints and conditional log scores from the bootstrap fits (Section 6.3).
# Python 3 with numpy only. Run from the root of the repository:  bash case_study/run/footprints.sh
# About 7 s per bootstrap sample and model, so about 45 minutes in total for the 3 trees and the model
# without graph (100 samples each). Set CASE_RESULTS_DIR=case_study/results_test to use test results.
set -e
RESULTS=${CASE_RESULTS_DIR:-case_study/results}
PY=case_study/run/python
for TREE in MST_tree_kn0.15 MST_tree_kn0.015 GICS_tree; do
  python3 $PY/failure_patterns_99_95.py . $TREE $RESULTS/$TREE/failure_patterns_99_95
  python3 $PY/failure_patterns_99_95_summary.py $RESULTS/$TREE/failure_patterns_99_95
done
python3 $PY/failure_patterns_99_95_unstructured.py . mix_HR_unstructure $RESULTS/mix_HR_unstructure/failure_patterns_99_95
python3 $PY/failure_patterns_99_95_unstructured_summary.py $RESULTS/MST_tree_kn0.15/failure_patterns_99_95 \
  $RESULTS/mix_HR_unstructure/failure_patterns_99_95 $RESULTS/mix_HR_unstructure/failure_patterns_99_95_comparison_MST_tree_kn0.15.csv
