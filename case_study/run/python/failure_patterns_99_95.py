"""
Pre-specified failure patterns: for every set J of components,
    E_J = {X_j >= 100 (j in J), X_l <= 20 (l not in J)},
with X the residuals on the unit-Pareto scale of the training period, X_j = 1 / (1 - F_j(Z_j)), so that 100 and 20 are
the 0.99- and 0.95-quantiles of every component. Under a model with exponent measure Lambda,
    P(X in E_J) ~ Lambda(B_J) / 100,   B_J = {x_J >= 1, x_{V \\ J} <= 0.2},
    P(X in E_J | max_j X_j >= 100) ~ Lambda(B_J) / ell(1).
Days with max_j X_j >= 100 that fall in no E_J (some other component between 20 and 100) are "ambiguous";
days with max_j X_j < 100 are "none".

Lambda(B_J) for all J at once. With W^(r) the tail tree rooted at r (W_r = 1) and r the index of the largest
coordinate (W_i < 1 for i != r),
    Lambda(A) = sum_r int_0^inf P(u W^(r) in A, W^(r)_i < 1 for i != r) u^{-2} du.
Sorting W in decreasing order, w_(1) = 1 >= w_(2) >= ..., the point u W lies in B_J for J = the k largest coordinates
exactly when 1 / w_(k) <= u <= 0.2 / w_(k+1), which contributes (w_(k) - 5 w_(k+1))^+ (w_(d+1) = 0). No other J gets
mass from this draw. ell(1) = sum_r P(W^(r)_i < 1 for i != r), as in ell_one_mc.

Output (for one tree):
  <out>_patterns.csv : per bootstrap sample b, model (mix / HR) and pattern J: Lambda(B_J), cond = Lambda(B_J)/ell(1),
                       p = Lambda(B_J)/100 and the expected test count n_test * p; rows also for "ambiguous" and "none".
  <out>_observed.csv : observed counts per pattern in the test period and in the training period.
  <out>_scores.csv   : per b and model, log scores of the test days, unconditional (categories J, ambiguous, none)
                       and conditional on max_j X_j >= 100 (categories J, ambiguous). A pattern observed in the test
                       period with zero Monte Carlo mass gets probability floor (default 1e-8 per day, conditional
                       1e-6), and the number of such days is reported.

Usage, from the root of the repository (numpy only):
  python3 case_study/run/python/failure_patterns_99_95.py . MST_tree_kn0.15 case_study/results/MST_tree_kn0.15/failure_patterns_99_95
Arguments: repo root, tree folder, output prefix, draws per root (default 2e5), number of bootstrap samples (0 = all).
"""
import os, sys, glob, csv
from collections import Counter
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rds import read_rds
from failure_probabilities_tail_tree import INDICES, TEST_START, TEST_END, matrix, xts_frame, orient

HI, LO = 100.0, 20.0                     # 0.99- and 0.95-quantiles on the unit-Pareto scale
FLOOR, FLOOR_COND = 1e-8, 1e-6


def pareto_data(repo):
    """Training and test residuals on the unit-Pareto scale of the training period (ranks / (n + 1))."""
    Ztr, cols, _ = xts_frame(read_rds(os.path.join(repo, "case_study/data/garch_2021.rds"))["Z"])
    Ztr = Ztr[:, [cols.index(c) for c in INDICES]]
    Zte, cols_te, dates_te = xts_frame(read_rds(os.path.join(repo, "case_study/data/Agnostic_Garch_2022_26.rds"))["Z"])
    Zte = Zte[:, [cols_te.index(c) for c in INDICES]]
    sel = (dates_te >= TEST_START) & (dates_te <= TEST_END)
    Zte = Zte[sel]
    n, d = Ztr.shape
    Xtr = 1 / (1 - (Ztr.argsort(axis=0).argsort(axis=0) + 1.0) / (n + 1))
    S = np.sort(Ztr, axis=0)
    Xte = np.column_stack([1 / (1 - np.searchsorted(S[:, j], Zte[:, j], side="right") / (n + 1)) for j in range(d)])
    return Xtr, Xte


def category(x):
    """Pattern of one day: the set J as a '+'-joined string, 'ambiguous' or 'none'."""
    if x.max() < HI:
        return "none"
    J = x >= HI
    if np.all(x[~J] <= LO):
        return "+".join(INDICES[j] for j in np.flatnonzero(J))
    return "ambiguous"


def pattern_masses(edges, gamma, m, d, n, rng):
    """Lambda(B_J) for all J with positive Monte Carlo mass (dict frozenset -> mass), and ell(1)."""
    mass = Counter()
    ell = 0.0
    for root in range(d):
        order, parent, pedge = orient(edges, d, root)
        logW = np.zeros((n, d)); alive = np.ones((n, d), dtype=bool)
        for v in order[1:]:
            e, p = pedge[v], parent[v]
            g = gamma[e]
            alive[:, v] = alive[:, p] & (rng.uniform(size=n) < m[e])
            logW[:, v] = logW[:, p] + np.sqrt(g) * rng.standard_normal(n) - g / 2
        W = np.where(alive, np.exp(logW), 0.0)
        others = np.delete(W, root, axis=1)
        keep = others.max(axis=1) < 1
        ell += keep.mean()
        W = W[keep]
        idx = np.argsort(-W, axis=1)                       # root first, since W_root = 1 > others
        w = np.take_along_axis(W, idx, axis=1)
        w_next = np.c_[w[:, 1:], np.zeros(len(w))]
        contrib = np.maximum(w - 5 * w_next, 0.0) / n      # column k-1: J = the k largest coordinates
        rows, ks = np.nonzero(contrib)
        for i, k in zip(rows, ks):
            mass[frozenset(idx[i, :k + 1].tolist())] += contrib[i, k]
    return mass, ell


def name(J):
    return "+".join(INDICES[j] for j in sorted(J))


def main(repo, tree, out, n_mc=200000, n_boot=0, seed=1):
    d = len(INDICES)
    Xtr, Xte = pareto_data(repo)
    n_test = Xte.shape[0]
    obs_te = Counter(category(x) for x in Xte)
    obs_tr = Counter(category(x) for x in Xtr)
    with open(out + "_observed.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["pattern", "test", "train"])
        for c in sorted(set(obs_te) | set(obs_tr), key=lambda c: (-obs_te[c], c)):
            w.writerow([c, obs_te[c], obs_tr[c]])
        w.writerow(["n_days", n_test, Xtr.shape[0]])
    t = read_rds(os.path.join(repo, os.environ.get("CASE_RESULTS_DIR", "case_study/results"), tree, "tree.rds"))
    edges = np.c_[np.array(t[2], int), np.array(t[3], int)]
    files = sorted(glob.glob(os.path.join(repo, os.environ.get("CASE_RESULTS_DIR", "case_study/results"), tree, "bootstrap", "boot_*.rds")))
    if n_boot > 0:
        files = files[:n_boot]
    rng = np.random.default_rng(seed)
    prow, srow = [], []
    n_ext = sum(v for c, v in obs_te.items() if c != "none")
    for f in files:
        o = read_rds(f)
        b = int(list(o["b"])[0])
        P = matrix(o["parameters"])
        H = matrix(o["HR_Gamma"])
        models = {"mix": (P[:, 1], P[:, 0]),
                  "HR": (H[edges[:, 0], edges[:, 1]], np.ones(len(edges)))}
        for mod, (gamma, m) in models.items():
            mass, ell = pattern_masses(edges, gamma, m, d, n_mc, rng)
            named = {name(J): v for J, v in mass.items()}
            amb = ell - sum(named.values())
            for c, v in sorted(named.items(), key=lambda kv: -kv[1]):
                prow.append(dict(b=b, model=mod, pattern=c, Lambda=v, cond=v / ell, p=v / HI, exp_test=n_test * v / HI))
            prow.append(dict(b=b, model=mod, pattern="ambiguous", Lambda=amb, cond=amb / ell, p=amb / HI,
                             exp_test=n_test * amb / HI))
            prow.append(dict(b=b, model=mod, pattern="none", Lambda=np.nan, cond=np.nan, p=1 - ell / HI,
                             exp_test=n_test * (1 - ell / HI)))
            ls = lsc = 0.0; n_zero = 0
            for c, k in obs_te.items():
                if c == "none":
                    ls += k * np.log(1 - ell / HI); continue
                v = amb if c == "ambiguous" else named.get(c, 0.0)
                if v <= 0:
                    n_zero += k
                ls += k * np.log(max(v / HI, FLOOR))
                lsc += k * np.log(max(v / ell, FLOOR_COND))
            srow.append(dict(b=b, model=mod, ell1=ell, exp_extreme_days=n_test * ell / HI, obs_extreme_days=n_ext,
                             logscore=ls, logscore_cond=lsc, days_zero_mass=n_zero))
        print(f"{tree} b={b} done", flush=True)
    for suffix, rows in (("_patterns.csv", prow), ("_scores.csv", srow)):
        with open(out + suffix, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], *(int(x) for x in a[3:]))
