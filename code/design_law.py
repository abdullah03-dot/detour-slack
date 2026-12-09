"""design_law.py -- closed-form regime boundary for corner-to-corner grid requests.

Uses the general clean-path profile (Corollary 1 in the paper):
    a path with h = h* + k hops, a diagonal and b cardinal links, reaches the
    opposite corner only if b <= 2k and b is even; F_e2e increases with b at
    fixed h (w_c > w_d, cardinal links shorter), so the best clean path has
        b(k) = 2k                 if k <= h* = N-1
             = h   (h even)       otherwise
             = h-1 (h odd)
    and F*(k) = F_e2e(lambda^(h-1) w_c^b w_d^(h-b), D = b + sqrt2 (h-b)).

The closed form is checked against exhaustive enumeration (qunet_tqe.clean_profile)
before use. Outputs results_tqe/design_law.json:
  * slack maps over (N, r) for three memory channels and several raw-pair
    generation rates (purification latency);
  * the smallest coherence time T2 for which s >= 1 (routing matters) and s >= 0
    (the request is feasible at all), per (N, r, rate, channel), and the r that
    minimises it;
  * the threshold margin F*(k) - F_th of every E1 configuration.
"""
from __future__ import annotations

import json
import math

import numpy as np

import qunet_tqe as q
from qunet_tqe import F_TH, Physics, Topology

SQ2 = math.sqrt(2.0)


def wcd(ph: Physics):
    wc = (4 * ph.purify(ph.clean_F(1.0)) - 1) / 3
    wd = (4 * ph.purify(ph.clean_F(SQ2)) - 1) / 3
    return wc, wd


def fstar(ph: Physics, N: int, k: int, wc: float, wd: float) -> float:
    hs = N - 1
    h = hs + k
    if k <= hs:
        b = 2 * k
    else:
        b = h if h % 2 == 0 else h - 1
    a = h - b
    if b < 0 or a < 0:
        return 0.0
    S = b * math.log(wc) + a * math.log(wd)
    return ph.e2e(S, h, b * 1.0 + a * SQ2)


def slack(ph: Physics, N: int, kmax: int = 40) -> int:
    wc, wd = wcd(ph)
    if fstar(ph, N, 0, wc, wd) < F_TH:
        return -1
    s = 0
    while s < kmax and fstar(ph, N, s + 1, wc, wd) >= F_TH:
        s += 1
    return s


def min_T2(N: int, r: int, target: int, **kw) -> float:
    """Smallest T2 (s) with slack >= target; inf if not reached by 1e4 s.
    Slack is non-decreasing in T2 (every channel's decay is monotone)."""
    lo, hi = 1e-4, 1e4
    if slack(Physics(rounds=r, T2=hi, **kw), N) < target:
        return math.inf
    if slack(Physics(rounds=r, T2=lo, **kw), N) >= target:
        return lo
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if slack(Physics(rounds=r, T2=mid, **kw), N) >= target:
            hi = mid
        else:
            lo = mid
    return hi


def check_closed_form():
    """Closed form vs exhaustive enumeration, every (N, r) with N <= 6, k <= s+1."""
    bad = 0
    n = 0
    for N in [4, 5, 6]:
        T = Topology.grid(N)
        for r in [1, 2, 3, 4, 5]:
            for kw in [{}, {"memory": "depol2"}, {"gen_rate": 1e3}]:
                ph = Physics(rounds=r, **kw)
                wc, wd = wcd(ph)
                prof = q.clean_profile(T, ph, 0, N * N - 1, extra=min(6, 2 * N))
                for h, F in prof.items():
                    k = h - (N - 1)
                    n += 1
                    if abs(F - fstar(ph, N, k, wc, wd)) > 1e-12:
                        bad += 1
                        print("closed form mismatch", N, r, kw, k, F, fstar(ph, N, k, wc, wd))
    return n, bad


# ---------------------------------------------------------------- DEJMPS (Bell-diagonal) closed form
# The same composition argument with vector link states: a path with b axial and a
# diagonal clean links delivers correlations c_j = lambda^(h-1) c_ax,j^b c_dg,j^a
# (belldiag.py), and replacing one diagonal by two axial links multiplies every c_j
# by lambda c_ax,j^2 / c_dg,j < 1 (checked below) and adds length, so the best
# composition is the same as for Werner links.

def _bd_phys(scheme, **kw):
    import qunet_bd as QB
    return QB.PhysicsBD(scheme=scheme, **kw)


def corr_cd(ph):
    import numpy as _np
    cax = _np.array(ph.link(ph.clean_F(1.0))[0])
    cdg = _np.array(ph.link(ph.clean_F(SQ2))[0])
    return cax, cdg


def fstar_s(ph, N: int, k: int) -> float:
    hs = N - 1
    h = hs + k
    b = 2 * k if k <= hs else (h if h % 2 == 0 else h - 1)
    a = h - b
    if b < 0 or a < 0:
        return 0.0
    import numpy as _np
    cax, cdg = corr_cd(ph)
    S = b * _np.log(cax) + a * _np.log(cdg)
    return ph.e2e_vec(S, h, b * 1.0 + a * SQ2)


def slack_s(ph, N: int, kmax: int = 200) -> int:
    if fstar_s(ph, N, 0) < F_TH:
        return -1
    s = 0
    while s < kmax and fstar_s(ph, N, s + 1) >= F_TH:
        s += 1
    return s


def min_T2_s(N: int, r: int, target: int, scheme: str, **kw) -> float:
    lo, hi = 1e-4, 1e4
    if slack_s(_bd_phys(scheme, rounds=r, T2=hi, **kw), N) < target:
        return math.inf
    if slack_s(_bd_phys(scheme, rounds=r, T2=lo, **kw), N) >= target:
        return lo
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if slack_s(_bd_phys(scheme, rounds=r, T2=mid, **kw), N) >= target:
            hi = mid
        else:
            lo = mid
    return hi


def path_with_mix(N: int, h: int, b: int, limit: int = 2_000_000):
    """A simple corner-to-corner path on the N x N king graph with exactly h hops,
    b of them axial and h - b diagonal, or None. Depth-first search with exact
    reachability pruning (displacement, hop budget and parity); gives up after
    `limit` node expansions (returns "unknown")."""
    a = h - b
    if a < 0 or b < 0:
        return None
    tgt = (N - 1, N - 1)
    seen = {(0, 0)}
    path = [(0, 0)]
    count = [0]
    AX = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    DG = [(1, 1), (1, -1), (-1, 1), (-1, -1)]

    def ok(x, y, ar, br):
        dx, dy = abs(tgt[0] - x), abs(tgt[1] - y)
        return (dx + dy <= br + 2 * ar and max(dx, dy) <= ar + br and (dx + dy - br) % 2 == 0)

    def dfs(x, y, ar, br):
        count[0] += 1
        if count[0] > limit:
            raise TimeoutError
        if ar == 0 and br == 0:
            return (x, y) == tgt
        for moves, da, db in ((AX, 0, 1), (DG, 1, 0)):
            if (br if db else ar) == 0:
                continue
            for mx, my in moves:
                nx, ny = x + mx, y + my
                if 0 <= nx < N and 0 <= ny < N and (nx, ny) not in seen and ok(nx, ny, ar - da, br - db):
                    seen.add((nx, ny)); path.append((nx, ny))
                    if dfs(nx, ny, ar - da, br - db):
                        return True
                    seen.discard((nx, ny)); path.pop()
        return False

    try:
        return list(path) if ok(0, 0, a, b) and dfs(0, 0, a, b) else None
    except TimeoutError:
        return "unknown"


def exact_slack_s(ph, N: int):
    """Slack with achievability checked: the closed form F*(k) is an upper bound for
    every k (no composition with fewer axial links can do better); for the largest k
    with F*(k) >= F_th, search for a simple path with the optimal mix, and if none
    exists, try the next mixes and smaller k. Returns (s, status) with status
    "exact" or "upper bound" (search gave up)."""
    import numpy as _np
    s_cf = slack_s(ph, N)
    if s_cf < 0:
        return -1, "exact"
    hs = N - 1
    cax, cdg = corr_cd(ph)
    for k in range(s_cf, -1, -1):
        h = hs + k
        bmax = 2 * k if k <= hs else (h if h % 2 == 0 else h - 1)
        for b in range(bmax, -1, -2):          # parity: corner to corner needs b = h* + k - a ... same parity as bmax
            F = ph.e2e_vec(b * _np.log(cax) + (h - b) * _np.log(cdg), h, b + (h - b) * SQ2)
            if F < F_TH:
                break                           # fewer axial links only lowers F
            found = path_with_mix(N, h, b)
            if found == "unknown":
                return s_cf, "upper bound"
            if found:
                return k, "exact"
    return 0, "exact"



def main():
    out = {}
    n, bad = check_closed_form()
    out["closed_form_check"] = {"cases": n, "mismatches": bad}
    print(f"closed form vs enumeration: {n} cases, {bad} mismatches")

    NS, RS = [4, 5, 6, 7, 8], [1, 2, 3, 4, 5, 6]
    RATES = [math.inf, 1e5, 1e4, 3e3, 1e3, 3e2, 1e2]
    MEMS = ["half", "depol2", "deph2"]

    # slack maps at the default T2 = 0.1 s
    maps = {}
    for mem in MEMS:
        for R in RATES:
            key = f"{mem}_R{'inf' if math.isinf(R) else int(R)}"
            maps[key] = {str(N): [slack(Physics(rounds=r, memory=mem, gen_rate=R), N) for r in RS] for N in NS}
    out["slack_maps_T2_0.1"] = {"rounds": RS, "maps": maps}

    # minimum T2 for s >= 1 and s >= 0
    req = {}
    for mem in MEMS:
        for R in RATES:
            rk = "inf" if math.isinf(R) else str(int(R))
            for N in NS:
                for target in (0, 1):
                    vals = [min_T2(N, r, target, memory=mem, gen_rate=R) for r in RS]
                    finite = [(v, r) for v, r in zip(vals, RS) if math.isfinite(v)]
                    best = min(finite) if finite else (math.inf, None)
                    req[f"{mem}|{rk}|{N}|{target}"] = {"by_r": vals, "best_T2": best[0], "best_r": best[1]}
    out["min_T2"] = req
    out["rates"] = ["inf" if math.isinf(R) else R for R in RATES]
    out["rounds"] = RS

    # E1 threshold margins
    marg = {}
    for N in NS:
        for r in [1, 2, 3, 4, 5]:
            ph = Physics(rounds=r)
            wc, wd = wcd(ph)
            s = slack(ph, N)
            ks = list(range(0, max(s, 0) + 2))
            marg[f"g{N}_r{r}"] = {"slack": s, "Fstar": [fstar(ph, N, k, wc, wd) for k in ks],
                                  "margin_last_pass": (fstar(ph, N, s, wc, wd) - F_TH) if s >= 0 else None,
                                  "margin_first_fail": F_TH - fstar(ph, N, s + 1, wc, wd)}
    out["margins"] = marg

    # (a) regime maps under each memory channel at several T2: does each round
    #     still extend the routing-sensitive regime by about one grid size?
    cm = {}
    for mem in MEMS:
        for T2 in [0.1, 0.2, 0.3, 0.5, 1.0, 2.0]:
            cm[f"{mem}_T{T2:g}"] = {str(N): [slack(Physics(rounds=r, memory=mem, T2=T2), N) for r in RS] for N in NS}
    out["channel_maps"] = cm
    # largest grid with s >= 1 for each r, per channel and T2
    edge = {}
    for key, m in cm.items():
        edge[key] = [max([N for N in NS if m[str(N)][i] >= 1], default=None) for i in range(len(RS))]
    out["channel_edge"] = edge

    # (b) kappa sweep: min T2 for s >= 1 on 5x5 (best r), R = inf and 1 kHz
    ks = {}
    for kap in [0.0005, 0.001, 0.002, 0.005]:
        for mem in ["half", "depol2"]:
            for R_ in [math.inf, 1e3]:
                vals = [min_T2(5, r, 1, memory=mem, gen_rate=R_, kappa=kap) for r in RS]
                fin = [(v, r) for v, r in zip(vals, RS) if math.isfinite(v)]
                b = min(fin) if fin else (math.inf, None)
                ks[f"{kap*1000:g}|{mem}|{'inf' if math.isinf(R_) else int(R_)}"] = {"best_T2": b[0], "best_r": b[1]}
    out["kappa_sweep"] = ks

    # (c) pessimistic latency charge (depolarizing memories, exact in Werner form):
    #     every link's purified pair waits the full purification time C_r/R in its two
    #     memories (w_e -> w_e e^{-2 t/T2}); the end-to-end pair then waits kappa*D.
    def slack_links(r, T2, R_, N, kap=0.002):
        ph = Physics(rounds=r, memory="depol2", T2=T2, kappa=kap)       # gen_rate inf: no e2e latency
        t = Physics(rounds=r, gen_rate=R_).t_purify()
        wc, wd = wcd(ph)
        f = math.exp(-2.0 * t / T2)
        wc, wd = wc * f, wd * f
        if fstar(ph, N, 0, wc, wd) < F_TH:
            return -1
        s_ = 0
        while s_ < 40 and fstar(ph, N, s_ + 1, wc, wd) >= F_TH:
            s_ += 1
        return s_

    def minT2_links(N, r, R_):
        lo, hi = 1e-4, 1e4
        if slack_links(r, hi, R_, N) < 1:
            return math.inf
        for _ in range(60):
            mid = math.sqrt(lo * hi)
            if slack_links(r, mid, R_, N) >= 1:
                hi = mid
            else:
                lo = mid
        return hi
    pl = {}
    for R_ in [1e4, 1e3, 3e2, 1e2]:
        for N in [4, 5, 6, 7]:
            vals = [minT2_links(N, r, R_) for r in RS]
            fin = [(v, r) for v, r in zip(vals, RS) if math.isfinite(v)]
            b = min(fin) if fin else (math.inf, None)
            pl[f"{int(R_)}|{N}"] = {"best_T2": b[0], "best_r": b[1], "by_r": vals}
    out["latency_all_links_depol2"] = pl

    # (d) coherence times at which each per-qubit channel reproduces the regime map of the
    #     baseline map at T2 = 0.1 s call for call (class -1 / 0 / >=1 for grids 4-8, r = 1-5),
    #     scanned in steps of 1 ms.
    def cls(x):
        return -1 if x < 0 else (0 if x == 0 else 1)
    base = {(N, r): cls(slack(Physics(rounds=r), N)) for N in range(4, 9) for r in range(1, 6)}
    eq = {}
    for mem in ("deph2", "depol2"):
        ok = [T for T in (0.1 + 0.001 * i for i in range(0, 500))
              if all(cls(slack(Physics(rounds=r, T2=T, memory=mem), N)) == base[(N, r)]
                     for N in range(4, 9) for r in range(1, 6))]
        # the matching set must be one contiguous interval
        assert ok and all(abs((b - a) - 0.001) < 1e-9 for a, b in zip(ok, ok[1:])), mem
        eq[mem] = {"lo": ok[0], "hi": ok[-1]}
    out["channel_equiv_T2"] = eq

    # raw-pair cost per purified pair (diagonal link, the slowest)
    ph = Physics()
    out["pairs_diag"] = {str(r): q.purify_cost(ph.clean_F(SQ2), r)[0] for r in range(0, 7)}

    # (e) DEJMPS: certified slack (closed form, each value attained by an explicit
    #     path) at the defaults (baseline map, T2 = 0.1 s, R = inf), next to twirled BBPSSW, and the
    #     cells of the discrete-event regime table (Supplementary Table S1) for cross-checking.
    dj = {}
    for scheme in ("bbpssw", "dejmps"):
        for N in NS:
            row = []
            for r in RS:
                s_, st = exact_slack_s(_bd_phys(scheme, rounds=r), N)
                assert st == "exact", (scheme, N, r)
                row.append(s_)
            dj[f"{scheme}|{N}"] = row
    for N in NS:      # the Bell-diagonal BBPSSW slack equals the Werner closed form
        assert dj[f"bbpssw|{N}"] == maps["half_Rinf"][str(N)], N
    cells = {}
    for N, r in ((5, 3), (5, 4), (6, 3), (6, 4)):
        for mem, T2 in (("half", 0.1), ("deph2", 0.2), ("depol2", 0.3)):
            cells[f"g{N}_r{r}|{mem}"] = exact_slack_s(_bd_phys("dejmps", rounds=r, memory=mem, T2=T2), N)[0]
    # DEJMPS design chart on 5x5 at the discrete-event points (kappa = 2 ms/km, s >= 1)
    djT = {}
    for mem in MEMS:
        for R_ in (1e3, 1e2):
            for r in (2, 3):
                djT[f"{mem}|{int(R_)}|{r}"] = min_T2_s(5, r, 1, "dejmps", gen_rate=R_, memory=mem)
    pc = _bd_phys("dejmps", rounds=3)
    out["dejmps"] = {"slack": dj, "des_cells": cells, "min_T2_5x5": djT,
                     "pairs_diag": {str(r): _bd_phys("dejmps", rounds=r).link(ph.clean_F(SQ2))[1] for r in range(0, 7)},
                     "corr_min_r3": float(min(min(corr_cd(pc)[0]), min(corr_cd(pc)[1])))}

    # (f) pessimistic accounting for every memory channel, in Bell-diagonal form:
    #     each link's purified pair decays for C_r/R under the channel, then pairs are composed and
    #     the end-to-end pair is stored for kappa*D. For depolarizing memories it equals (c).
    import belldiag as BDx

    def slack_links_any(r, T2, R_, N, mem, kap=0.002):
        ph_ = Physics(rounds=r)
        t = Physics(rounds=r, gen_rate=R_).t_purify()
        wc, wd = wcd(ph_)
        cax = BDx.decay((wc, wc, wc), t, mem, T2)
        cdg = BDx.decay((wd, wd, wd), t, mem, T2)

        def F(k):
            hs = N - 1; h = hs + k
            bb = 2 * k if k <= hs else (h if h % 2 == 0 else h - 1)
            a = h - bb
            c = [ph_.lam_swap ** (h - 1) * cax[j] ** bb * cdg[j] ** a for j in range(3)]
            return BDx.fid(BDx.decay(tuple(c), kap * (bb + a * SQ2), mem, T2))
        if F(0) < F_TH:
            return -1
        s_ = 0
        while s_ < 40 and F(s_ + 1) >= F_TH:
            s_ += 1
        return s_

    def minT2_links_any(N, r, R_, mem):
        lo, hi = 1e-4, 1e4
        if slack_links_any(r, hi, R_, N, mem) < 1:
            return math.inf
        for _ in range(60):
            mid = math.sqrt(lo * hi)
            if slack_links_any(r, mid, R_, N, mem) >= 1:
                hi = mid
            else:
                lo = mid
        return hi
    pla = {}
    for mem in MEMS:
        for R_ in [1e4, 3e3, 1e3, 3e2, 1e2]:
            for N in NS:
                vals = [minT2_links_any(N, r, R_, mem) for r in RS]
                fin = [(v, r) for v, r in zip(vals, RS) if math.isfinite(v)]
                b_ = min(fin) if fin else (math.inf, None)
                pla[f"{mem}|{int(R_)}|{N}"] = {"best_T2": b_[0], "best_r": b_[1], "by_r": vals}
    for R_ in [1e4, 1e3, 3e2, 1e2]:
        for N in (4, 5, 6, 7):
            a1, a2 = pla[f"depol2|{int(R_)}|{N}"]["by_r"], pl[f"{int(R_)}|{N}"]["by_r"]
            assert all((math.isinf(x) and math.isinf(y)) or abs(x / y - 1) < 1e-6 for x, y in zip(a1, a2)), (R_, N)
    out["latency_all_links"] = pla

    json.dump(out, open("results_tqe/design_law.json", "w"), indent=1,
              default=lambda x: None if (isinstance(x, float) and math.isinf(x)) else x)
    print("saved results_tqe/design_law.json")


if __name__ == "__main__":
    main()
