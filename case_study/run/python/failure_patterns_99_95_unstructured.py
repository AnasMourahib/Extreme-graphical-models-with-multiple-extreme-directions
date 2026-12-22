"""
Pattern probabilities of the mixture HR model without graph (PLS fit), for the pre-specified failure patterns of
failure_patterns_99_95.py:
    B_J = {x_J >= 1, x_{V \\ J} <= 0.2},   P(pattern J | max_j X_j >= 100) ~ Lambda(B_J) / ell(1).

Model. Lambda = sum_k Lambda_k, where Lambda_k is the image of the HR exponent measure with variogram Gamma_{S_k} on
the support S_k = {j : a_jk > 0} of column k under y -> (a_jk y_j)_{j in S_k} (zero outside S_k). This gives unit
margins: Lambda({x_j > 1}) = sum_k a_jk = 1.

Monte Carlo. For the HR exponent measure on S (unit margins) and m in S, the extremal function W^(m) has W_m = 1 and
log W_j = Z_j - Gamma_jm / 2 (j in S \\ {m}), Z ~ N(0, Sigma^(m)), Sigma^(m)_ij = (Gamma_im + Gamma_jm - Gamma_ij) / 2.
Splitting by the index of the largest coordinate,
    Lambda_k(A) = sum_{m in S_k} int_0^inf P(u a_k * W^(m) in A, W^(m)_i < 1 for i != m) u^{-2} du.
For a draw with v = a_k * W^(m) sorted decreasingly, v_(1) >= v_(2) >= ..., the point u v lies in B_J for J = the k
largest coordinates exactly when 1 / v_(k) <= u <= 0.2 / v_(k+1), which contributes (v_(k) - 5 v_(k+1))^+
(v_(d+1) = 0); no other J gets mass from this draw. The draw contributes max_j v_j to ell(1) = Lambda([0, 1]^c).

Output, in the format of failure_patterns_99_95.py, with model = "unstructured":
  <out>_patterns.csv, <out>_scores.csv (and <out>_observed.csv, identical to the one of the trees).

Usage, from the root of the repository (numpy only):
  python3 case_study/run/python/failure_patterns_99_95_unstructured.py . mix_HR_unstructure case_study/results/mix_HR_unstructure/failure_patterns_99_95
Arguments: repo root, results folder, output prefix, draws per root (default 2e5), number of bootstrap samples (0 = all).
"""
import os, sys, glob, csv, time
from collections import Counter
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rds import read_rds
from failure_probabilities_tail_tree import INDICES, matrix
from failure_patterns_99_95 import HI, FLOOR, FLOOR_COND, pareto_data, category

MODEL = "unstructured"


def pattern_masses(A, Gamma, n, rng):
    """Lambda(B_J) for all J (array indexed by the bit mask of J) and ell(1)."""
    d, r = A.shape
    mass = np.zeros(2 ** d)
    ell = 0.0
    for k in range(r):
        S = np.flatnonzero(A[:, k] > 0)
        a = A[S, k]
        s = len(S)
        for i_m in range(s):
            others = np.delete(np.arange(s), i_m)
            W = np.ones((n, s))
            if s > 1:
                g = Gamma[np.ix_(S, S)]
                Sigma = (g[others, i_m][:, None] + g[others, i_m][None, :] - g[np.ix_(others, others)]) / 2
                try:
                    L = np.linalg.cholesky(Sigma)
                except np.linalg.LinAlgError:                # numerically singular: clip the eigenvalues
                    e, U = np.linalg.eigh(Sigma)
                    L = U * np.sqrt(np.maximum(e, 1e-10))
                Z = rng.standard_normal((n, s - 1)) @ L.T
                W[:, others] = np.exp(Z - g[others, i_m] / 2)
                W = W[(W[:, others] < 1).all(axis=1)]
            v = W * a                                         # draws on the scale of x, coordinates in S
            ell += v.max(axis=1).sum() / n
            idx = np.argsort(-v, axis=1)
            vs = np.take_along_axis(v, idx, axis=1)
            v_next = np.c_[vs[:, 1:], np.zeros(len(vs))]
            contrib = np.maximum(vs - 5 * v_next, 0.0) / n    # column c: J = the c + 1 largest coordinates
            masks = np.cumsum(1 << S[idx], axis=1)            # bit mask of the c + 1 largest coordinates
            pos = contrib > 0
            mass += np.bincount(masks[pos], weights=contrib[pos], minlength=2 ** d)
    return mass, ell


def name(mask, d):
    return "+".join(INDICES[j] for j in range(d) if mask >> j & 1)


def main(repo, folder, out, n_mc=200000, n_boot=0, seed=1):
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
    files = sorted(glob.glob(os.path.join(repo, os.environ.get("CASE_RESULTS_DIR", "case_study/results"), folder, "bootstrap", "boot_*.rds")))
    if n_boot > 0:
        files = files[:n_boot]
    rng = np.random.default_rng(seed)
    prow, srow = [], []
    n_ext = sum(v for c, v in obs_te.items() if c != "none")
    for f in files:
        t0 = time.time()
        o = read_rds(f)
        b = int(list(o["b"])[0])
        A = matrix(o["A"]); Gamma = matrix(o["Gamma"])
        mass, ell = pattern_masses(A, Gamma, n_mc, rng)
        named = {name(J, d): mass[J] for J in np.flatnonzero(mass > 0)}
        amb = ell - sum(named.values())
        for c, v in sorted(named.items(), key=lambda kv: -kv[1]):
            prow.append(dict(b=b, model=MODEL, pattern=c, Lambda=v, cond=v / ell, p=v / HI, exp_test=n_test * v / HI))
        prow.append(dict(b=b, model=MODEL, pattern="ambiguous", Lambda=amb, cond=amb / ell, p=amb / HI,
                         exp_test=n_test * amb / HI))
        prow.append(dict(b=b, model=MODEL, pattern="none", Lambda=np.nan, cond=np.nan, p=1 - ell / HI,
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
        srow.append(dict(b=b, model=MODEL, ell1=ell, exp_extreme_days=n_test * ell / HI, obs_extreme_days=n_ext,
                         logscore=ls, logscore_cond=lsc, days_zero_mass=n_zero))
        print(f"{folder} b={b} done in {time.time() - t0:.1f} s", flush=True)
    for suffix, rows in (("_patterns.csv", prow), ("_scores.csv", srow)):
        with open(out + suffix, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], *(int(x) for x in a[3:]))
