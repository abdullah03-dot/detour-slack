"""stats_util.py -- shared statistics for make_tables.py and make_figures.py.

Headroom closed  H = (SR_policy - SR_BFS) / (SR_oracle - SR_BFS)  is a ratio of two
paired differences. When the policies are nested trial by trial (BFS success
implies policy success implies oracle success), H is exactly a binomial
proportion over the oracle-only trials and gets an exact Clopper-Pearson 95%
interval; otherwise a paired percentile bootstrap over trials (B resamples,
fixed seed; resamples with a non-positive gap are discarded). Tables and
figures share this function, so they report identical intervals.
"""
import numpy as np

_CACHE = {}


def trials(block: str):
    if block not in _CACHE:
        _CACHE[block] = np.load(f"results_tqe/trials/{block}.npz")
    return _CACHE[block]


def succ(block: str, key: str):
    Z = trials(block)
    pols = [str(p) for p in Z[key + "__policies"]]
    return Z[key + "__succ"], pols


def headroom_ci(block: str, key: str, pol: str, ref: str = "shortest", top: str = "oracle",
                B: int = 4000, seed: int = 12345):
    """Point estimate and 95% paired-bootstrap CI of the share of the ref->top gap
    closed by pol (in %). Returns (est, lo, hi); None if the gap is < 0.5 pp."""
    S, pols = succ(block, key)
    ab, rb, tb = (S[:, pols.index(x)] for x in (pol, ref, top))
    a, r, t = ab.astype(float), rb.astype(float), tb.astype(float)
    gap = t.mean() - r.mean()
    if gap < 0.005:
        return None
    est = 100 * (a.mean() - r.mean()) / gap
    # Nested case (ref succeeds => pol succeeds => top succeeds on every trial):
    # the share is exactly a binomial proportion over the trials where top
    # succeeds and ref fails, so use the exact Clopper-Pearson interval.
    if not np.any(rb & ~ab) and not np.any(ab & ~tb) and not np.any(rb & ~tb):
        from scipy.stats import beta
        m = int(np.sum(tb & ~rb))
        k = int(np.sum(ab & ~rb))
        lo = 0.0 if k == 0 else beta.ppf(0.025, k, m - k + 1)
        hi = 1.0 if k == m else beta.ppf(0.975, k + 1, m - k)
        return est, 100 * lo, 100 * hi
    rng = np.random.default_rng(seed)
    n = len(a)
    vals = np.empty(B)
    for b in range(B):
        i = rng.integers(0, n, n)
        g = t[i].mean() - r[i].mean()
        vals[b] = 100 * (a[i].mean() - r[i].mean()) / g if g > 0 else np.nan
    lo, hi = np.nanpercentile(vals, [2.5, 97.5])
    return est, lo, hi


def holm(pvals):
    """Holm step-down adjusted p-values (same order as input)."""
    p = np.asarray(pvals, float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (m - rank) * p[i])
        adj[i] = min(1.0, run)
    return adj
