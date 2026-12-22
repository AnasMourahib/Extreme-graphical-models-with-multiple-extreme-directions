"""
Comparison of the pattern probabilities given at least one 0.99-exceedance: mixture HR forest and HR tree of one tree
(failure_patterns_99_95.py) and the mixture HR model without graph (failure_patterns_99_95_unstructured.py).
Patterns shown: observed at least once in the test period, or bootstrap median >= 0.005 under at least one model;
the column "new" marks the patterns selected only through the model without graph.

Usage: python3 case_study/run/python/failure_patterns_99_95_unstructured_summary.py <tree prefix> <unstructured prefix> <output csv>
"""
import sys, csv
from collections import defaultdict
import numpy as np

THRESHOLD = 0.005


def load(prefix):
    vals = defaultdict(lambda: defaultdict(dict)); B = defaultdict(set)
    with open(prefix + "_patterns.csv") as fh:
        for r in csv.DictReader(fh):
            if r["pattern"] == "none":
                continue
            b = int(r["b"]); B[r["model"]].add(b); vals[r["model"]][r["pattern"]][b] = float(r["cond"])
    return vals, {m: sorted(s) for m, s in B.items()}


def quant(vals, B, m, J):
    x = np.array([vals[m].get(J, {}).get(b, 0.0) for b in B[m]])     # missing in a bootstrap sample = probability 0
    return np.quantile(x, [0.5, 0.05, 0.95])


def scores(prefix):
    S = defaultdict(list)
    with open(prefix + "_scores.csv") as fh:
        for r in csv.DictReader(fh):
            S[r["model"]].append(float(r["logscore_cond"]))
    return S


def main(tree_prefix, unstr_prefix, out):
    obs = {}
    with open(tree_prefix + "_observed.csv") as fh:
        for r in csv.DictReader(fh):
            obs[r["pattern"]] = (int(r["test"]), int(r["train"]))
    n_days = obs.pop("n_days")
    N_test = sum(v[0] for c, v in obs.items() if c != "none")
    N_train = sum(v[1] for c, v in obs.items() if c != "none")
    vt, Bt = load(tree_prefix); vu, Bu = load(unstr_prefix)
    vals = {**vt, **vu}; B = {**Bt, **Bu}
    models = ["mix", "HR", "unstructured"]
    pats = (set(vals["mix"]) | set(vals["HR"]) | set(vals["unstructured"]) | set(obs)) - {"none"}
    rows = []
    for J in pats:
        q = {m: quant(vals, B, m, J) for m in models}
        k_te, k_tr = obs.get(J, (0, 0))
        old = k_te > 0 or q["mix"][0] >= THRESHOLD or q["HR"][0] >= THRESHOLD
        new = (not old) and q["unstructured"][0] >= THRESHOLD
        if not (old or new):
            continue
        row = dict(pattern=J, new=int(new), obs_test=k_te, share_test=k_te / N_test, obs_train=k_tr, share_train=k_tr / N_train)
        for m in models:
            row[f"{m}_med"], row[f"{m}_q05"], row[f"{m}_q95"] = q[m]
        rows.append(row)
    rows.sort(key=lambda r: (r["pattern"] != "ambiguous", -r["share_test"], -r["unstructured_med"]))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"{'pattern':28s} new  test  train   mix-forest            HR-tree               no-graph")
    for r in rows:
        f = lambda m: f"{r[m+'_med']:.3f} [{r[m+'_q05']:.3f},{r[m+'_q95']:.3f}]"
        print(f"{r['pattern'][:28]:28s} {'*' if r['new'] else ' ':3s} {r['share_test']:5.3f} {r['share_train']:5.3f}   {f('mix')}  {f('HR')}  {f('unstructured')}")
    clear = [r for r in rows if r["pattern"] != "ambiguous"]
    print("total probability of clear patterns (all J):")
    for m in models:
        tot = np.array([sum(vals[m][J].get(b, 0.0) for J in vals[m] if J != "ambiguous") for b in B[m]])
        print(f"   {m:12s} {np.median(tot):.3f} [{np.quantile(tot,.05):.3f}, {np.quantile(tot,.95):.3f}]")
    print(f"   observed: test {1 - obs['ambiguous'][0] / N_test:.3f}, train {1 - obs['ambiguous'][1] / N_train:.3f}")
    S = {**scores(tree_prefix), **scores(unstr_prefix)}
    print("conditional log score over the", N_test, "test days with an exceedance (median [5%, 95%]):")
    for m in models:
        a = np.array(S[m]); print(f"   {m:12s} {np.median(a):8.1f} [{np.quantile(a,.05):.1f}, {np.quantile(a,.95):.1f}]")


if __name__ == "__main__":
    main(*sys.argv[1:4])
