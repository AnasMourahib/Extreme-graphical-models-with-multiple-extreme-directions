"""
Failure probabilities of the case study recomputed with the tail tree (Monte Carlo with
conditioning and importance sampling; lambda_mc is copied from
note_failure_probabilities/code/failure_prob_experiments.py).

For each tree and each bootstrap sample b (fits stored in case_study/results/<tree>/bootstrap):
    p_{J,t} = Lambda(B_{J,t}) / ell(1) * p_any            (Appendix L.2)
    P_{J,t} = 1 - (1 - p_{J,t})^{n_test}
for the mixture HR forest (edge parameters m_st, Gamma_st) and the HR tree (m = 1, HR_Gamma on edges).
  - thresholds critical_t as in event_thresholds() (scripts/S&P500/failure_probabilities_events_fast.R)
  - ell(1) = sum_j P( max_{i != j} W^(j)_i < 1 ), W^(j) the tail tree rooted at j
  - p_any = share of training days with at least one component above its 0.95-quantile
    (the old code used the bootstrap sample; that value was not stored)

Usage, from the root of the repository (numpy only; R files are read with rds.py in this folder):
  for t in GICS_tree MST_tree_kn0.15 MST_tree_kn0.015; do
    python3 case_study/run/python/failure_probabilities_tail_tree.py . $t case_study/results/$t/failure_probabilities_tail_tree.csv 500000 200000
  done
Arguments: repo root, tree folder, output CSV, draws per Lambda(B) (default 2e5), draws per root for ell(1) (default 2e5).
Output columns: p_mix, p_HR (new daily probabilities), relse_* (relative Monte Carlo standard errors),
p_*_old (inclusion-exclusion values stored in the bootstrap files, for comparison), thresholds.
About 12 s per bootstrap sample with 5e5 draws.
"""
import sys, glob, os
import numpy as np
from rds import read_rds

INDICES = ["SP500", "Technology", "Energy", "Financials", "Health", "Staples", "Treasury",
           "MSFT", "XOM", "HAL", "KRE", "JNJ", "BIIB", "Gold", "NEM"]
EVENTS = [("2022-01-03", ["Treasury", "Gold"]), ("2022-07-25", ["NEM"]),
          ("2023-03-15", ["Energy", "XOM", "HAL"]), ("2025-04-01", ["Health", "JNJ", "BIIB"]),
          ("2025-04-07", ["Treasury", "Gold"]), ("2026-01-30", ["Gold", "NEM"])]
TEST_START, TEST_END = "2022-01-01", "2026-09-30"


def matrix(v):
    return np.array(list(v), dtype=float).reshape(list(v.attr.get("dim")), order="F")


def xts_frame(v):
    """Matrix, column names and dates (YYYY-MM-DD) of an xts object."""
    M = matrix(v)
    cols = list(v.attr.get("dimnames")[1])
    idx = np.array(list(v.attr.get("index")), dtype=float)
    dates = np.array(idx.astype("datetime64[s]").astype("datetime64[D]").astype(str))
    return M, cols, dates


# ---------------------------------------------------------------- tail tree

def orient(edges, d, root):
    adj = {v: [] for v in range(d)}
    for e, (s, t) in enumerate(edges):
        adj[s].append((t, e)); adj[t].append((s, e))
    order, parent, pedge = [root], {root: None}, {root: None}
    for v in order:
        for w, e in adj[v]:
            if w not in parent:
                parent[w], pedge[w] = v, e
                order.append(w)
    return order, parent, pedge


def lambda_mc(q, J, edges, gamma, m, n, rng, root=None, cond=True, delta=None):
    """Lambda(B), B = {x >= 0: x_j > q_j (j in J), x_l <= 1 (l not in J)}."""
    d = len(q)
    root = J[int(np.argmax(q[J]))] if root is None else root
    delta = np.log(q[J].max()) + 0.25 if delta is None else delta
    order, parent, pedge = orient(edges, d, root)
    span = {v: v in J for v in range(d)}
    for v in reversed(order[1:]):
        if span[v]:
            span[parent[v]] = True
    logW = np.zeros((n, d)); alive = np.ones((n, d), dtype=bool)
    logw = np.zeros(n); const = 1.0
    for v in order[1:]:
        e, p = pedge[v], parent[v]
        g = gamma[e]
        z = rng.standard_normal(n); u = rng.uniform(size=n)
        if m[e] == 0 and span[v]:
            return 0.0, 0.0
        if span[v]:
            if cond:
                const *= m[e]; alive[:, v] = alive[:, p]
            else:
                alive[:, v] = alive[:, p] & (u < m[e])
        else:
            alive[:, v] = alive[:, p] & (u < m[e])
            if span[p] and delta != 0:
                mu = delta / np.sqrt(g)
                z = z - mu
                logw += np.where(alive[:, v], mu * z + mu**2 / 2, 0.0)
        logW[:, v] = logW[:, p] + np.sqrt(g) * z - g / 2
    W = np.where(alive, np.exp(logW), 0.0)
    Jc = [i for i in range(d) if i not in J]
    a = (W[:, J] / q[J]).min(axis=1)
    b = W[:, Jc].max(axis=1) if Jc else 0.0
    V = const * np.maximum(a - b, 0.0) * np.exp(logw)
    return V.mean(), V.std() / np.sqrt(n)


def ell_one_mc(edges, gamma, m, d, n, rng):
    """ell(1) = Lambda({x : x not <= 1}) = sum_j P(max_{i != j} W^(j)_i < 1)."""
    tot, var = 0.0, 0.0
    for root in range(d):
        order, parent, pedge = orient(edges, d, root)
        logW = np.zeros((n, d)); alive = np.ones((n, d), dtype=bool)
        for v in order[1:]:
            e, p = pedge[v], parent[v]
            g = gamma[e]
            alive[:, v] = alive[:, p] & (rng.uniform(size=n) < m[e])
            logW[:, v] = logW[:, p] + np.sqrt(g) * rng.standard_normal(n) - g / 2
        W = np.where(alive, np.exp(logW), 0.0)
        W[:, root] = 0.0
        ind = (W.max(axis=1) < 1).astype(float)
        tot += ind.mean(); var += ind.var() / n
    return tot, np.sqrt(var)


# ---------------------------------------------------------------- data, thresholds

def thresholds(repo):
    g = read_rds(os.path.join(repo, "case_study/data/garch_2021.rds"))
    Ztr, cols, _ = xts_frame(g["Z"])
    Ztr = Ztr[:, [cols.index(c) for c in INDICES]]
    Zte, cols_te, dates_te = xts_frame(read_rds(os.path.join(repo, "case_study/data/Agnostic_Garch_2022_26.rds"))["Z"])
    Zte = Zte[:, [cols_te.index(c) for c in INDICES]]
    n, d = Ztr.shape
    ranks = Ztr.argsort(axis=0).argsort(axis=0) + 1.0
    Xtr = 1 / (1 - ranks / (n + 1))
    q95 = np.quantile(Xtr, 0.95, axis=0)                 # R quantile type 7
    p_any = np.mean((Xtr > q95).any(axis=1))
    sel = (dates_te >= TEST_START) & (dates_te <= TEST_END)
    n_test = int(sel.sum())
    events = []
    for date, Jn in EVENTS:
        z = Zte[list(dates_te).index(date)]
        x = np.array([1 / (1 - np.sum(Ztr[:, j] <= z[j]) / (n + 1)) for j in range(d)])
        ct = x / q95
        J = [INDICES.index(c) for c in Jn]
        ct[[i for i in range(d) if i not in J]] = 1.0
        events.append((date, "+".join(Jn), J, ct))
    return events, p_any, n_test


def main(repo, tree, out, n_mc=200000, n_ell=200000, seed=1):
    events, p_any, n_test = thresholds(repo)
    t = read_rds(os.path.join(repo, os.environ.get("CASE_RESULTS_DIR", "case_study/results"), tree, "tree.rds"))
    edges = np.c_[np.array(t[2], int), np.array(t[3], int)]
    d = len(INDICES)
    files = sorted(glob.glob(os.path.join(repo, os.environ.get("CASE_RESULTS_DIR", "case_study/results"), tree, "bootstrap", "boot_*.rds")))
    rng = np.random.default_rng(seed)
    rows = []
    for f in files:
        o = read_rds(f)
        P = matrix(o["parameters"])
        m_mix, g_mix = P[:, 0], P[:, 1]
        H = matrix(o["HR_Gamma"])
        g_hr, m_hr = H[edges[:, 0], edges[:, 1]], np.ones(len(edges))
        old = o["failure_events"]
        ell_mix, se_ell_mix = ell_one_mc(edges, g_mix, m_mix, d, n_ell, rng)
        ell_hr, se_ell_hr = ell_one_mc(edges, g_hr, m_hr, d, n_ell, rng)
        b = int(list(o["b"])[0])
        for i, (date, Jn, J, ct) in enumerate(events):
            lm, sm = lambda_mc(ct, J, edges, g_mix, m_mix, n_mc, rng)
            lh, sh = lambda_mc(ct, J, edges, g_hr, m_hr, n_mc, rng)
            rows.append(dict(b=b, date=date, J=Jn,
                             p_mix=lm / ell_mix * p_any, p_HR=lh / ell_hr * p_any,
                             relse_mix=sm / lm if lm > 0 else np.nan, relse_HR=sh / lh if lh > 0 else np.nan,
                             p_mix_old=old["p_mix"][i], p_HR_old=old["p_HR"][i],
                             level_J_old=old["level_J"][i],
                             level_J_new=", ".join(f"{v:.2f}" for v in ct[J])))
        print(f"{tree} b={b}: ell(1) mix {ell_mix:.4f} (se {se_ell_mix:.4f}), HR {ell_hr:.4f}", flush=True)
    import csv
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print("p_any", p_any, "n_test", n_test)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], *(int(x) for x in a[3:]))
