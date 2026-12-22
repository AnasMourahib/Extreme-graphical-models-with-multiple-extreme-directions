"""
Summary of failure_patterns_99_95.py: bootstrap medians and 5%/95% quantiles per pattern and model, next to the observed
test counts; and the log scores (share of bootstrap samples in which the mixture HR forest has the higher score).

Usage: python3 case_study/run/python/failure_patterns_99_95_summary.py case_study/results/MST_tree_kn0.15/failure_patterns_99_95
Writes <prefix>_summary.csv.
"""
import sys, csv
from collections import defaultdict
import numpy as np


def main(prefix):
    obs = {}
    with open(prefix + "_observed.csv") as fh:
        for r in csv.DictReader(fh):
            obs[r["pattern"]] = (int(r["test"]), int(r["train"]))
    n_test = obs.pop("n_days")[0]
    n_boot = defaultdict(set)
    vals = defaultdict(lambda: defaultdict(dict))         # pattern -> model -> b -> (cond, exp_test)
    with open(prefix + "_patterns.csv") as fh:
        for r in csv.DictReader(fh):
            b = int(r["b"]); n_boot[r["model"]].add(b)
            cond = float(r["cond"]) if r["cond"] not in ("", "nan") else np.nan
            vals[r["pattern"]][r["model"]][b] = (cond, float(r["exp_test"]))
    B = {m: sorted(s) for m, s in n_boot.items()}
    n_ext_obs = sum(v[0] for c, v in obs.items() if c != "none")
    rows = []
    for c in set(vals) | set(obs):
        row = dict(pattern=c, obs_test=obs.get(c, (0, 0))[0], obs_train=obs.get(c, (0, 0))[1],
                   obs_share_test=obs.get(c, (0, 0))[0] / n_ext_obs if c != "none" else np.nan)
        for m in ("mix", "HR"):
            e = np.array([vals[c][m].get(b, (0.0, 0.0))[1] for b in B[m]])
            q = np.array([vals[c][m].get(b, (0.0, 0.0))[0] for b in B[m]])
            row[f"exp_test_{m}"] = np.median(e)
            row[f"exp_test_{m}_q05"], row[f"exp_test_{m}_q95"] = np.quantile(e, [0.05, 0.95])
            row[f"cond_{m}"] = np.nanmedian(q) if c != "none" else np.nan
        rows.append(row)
    rows.sort(key=lambda r: (r["pattern"] != "none", r["pattern"] != "ambiguous", -max(r["obs_test"], r["exp_test_mix"], r["exp_test_HR"])))
    with open(prefix + "_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    S = defaultdict(dict)
    with open(prefix + "_scores.csv") as fh:
        for r in csv.DictReader(fh):
            S[r["model"]][int(r["b"])] = r
    bs = sorted(set(S["mix"]) & set(S["HR"]))
    for key in ("logscore", "logscore_cond", "exp_extreme_days", "days_zero_mass"):
        a = np.array([float(S["mix"][b][key]) for b in bs]); h = np.array([float(S["HR"][b][key]) for b in bs])
        line = f"{key:18s} mix {np.median(a):9.2f} [{np.quantile(a,.05):.2f}, {np.quantile(a,.95):.2f}]   HR {np.median(h):9.2f} [{np.quantile(h,.05):.2f}, {np.quantile(h,.95):.2f}]"
        if key.startswith("logscore"):
            line += f"   mix higher in {np.mean(a > h):.0%} of {len(bs)} bootstraps"
        print(line)
    print("observed extreme days (max >= 100) in test:", n_ext_obs, "of", n_test)


if __name__ == "__main__":
    main(sys.argv[1])
