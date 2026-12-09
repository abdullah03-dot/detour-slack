"""test_qunet_bd.py -- the Bell-diagonal simulator against the Werner simulator and
against brute force.

1. scheme = "bbpssw": every policy's fidelity, success and hop count on every trial,
   the clean-path profile and the viable-path count equal qunet_tqe.py.
2. scheme = "dejmps": the vector oracle equals brute-force enumeration of simple
   paths (success decision and fidelity) on small grids.
Run:  python test_qunet_bd.py   (expects "all qunet_bd tests passed")
"""
import itertools

import numpy as np

import qunet_bd as QB
import qunet_tqe as Q
from qunet_tqe import F_TH, Physics, Topology

POL = ["shortest", "baseline", "full", "full_hop", "dijkstra", "dijkstra_w", "highest_fidelity", "oracle"]


def test_bbpssw_equal():
    worst, n = 0.0, 0
    for N, r, kw in [(4, 3, {}), (5, 3, {}), (6, 4, {}), (5, 3, {"memory": "depol2", "T2": 0.35}),
                     (5, 3, {"memory": "deph2", "T2": 0.23}), (5, 4, {"gen_rate": 1e4})]:
        topo = Topology.grid(N)
        ph, pb = Physics(rounds=r, **kw), QB.PhysicsBD(scheme="bbpssw", rounds=r, **kw)
        for seed in range(150):
            a = Q.run_trial(topo, ph, 0, N * N - 1, 20260922 + seed, POL)
            b = QB.run_trial(topo, pb, 0, N * N - 1, 20260922 + seed, POL)
            for p in POL:
                assert a[p][1] == b[p][1] and a[p][2] == b[p][2], (N, r, kw, seed, p, a[p], b[p])
                worst = max(worst, abs(a[p][0] - b[p][0]))
                n += 1
        pa = Q.clean_profile(topo, ph, 0, N * N - 1, extra=4)
        pbp = QB.clean_profile(topo, pb, 0, N * N - 1, extra=4)
        assert pa.keys() == pbp.keys()
        worst = max(worst, max(abs(pa[h] - pbp[h]) for h in pa))
        assert Q.viable_paths(topo, ph, 0, N * N - 1) == QB.viable_paths(topo, pb, 0, N * N - 1)
    assert worst < 1e-12, worst
    return n, worst


def brute(R, src, dst, hmax):
    t, best = R.topo, (-1.0, None)
    hop_rem = t.hops_to(dst)

    def dfs(u, path):
        nonlocal best
        if u == dst:
            F, ok, h = R.evaluate(path)
            if h - 1 > 0 and np.any(R.swap_u[: h - 1] < R.phys.p_swap_fail):
                return
            if F > best[0]:
                best = (F, list(path))
            return
        for v in t.adj[u]:
            if v in path or len(path) - 1 + 1 + hop_rem[v] > hmax:
                continue
            dfs(v, path + [v])

    dfs(src, [src])
    return best


def test_dejmps_oracle():
    ok_s = ok_f = n = 0
    for N, extra, seeds in [(4, 5, 25), (5, 3, 12)]:
        topo = Topology.grid(N)
        for r in [1, 2, 3]:
            for noise in [0.05, 0.08]:
                ph = QB.PhysicsBD(scheme="dejmps", noise=noise, rounds=r)
                for seed in range(seeds):
                    R = QB.RealisationBD(topo, ph, seed)
                    p, F, succ = QB.RouterBD(R, 0, N * N - 1).oracle(h_max=topo.hops_to(N * N - 1)[0] + extra)
                    Fb, pb = brute(R, 0, N * N - 1, topo.hops_to(N * N - 1)[0] + extra)
                    n += 1
                    ok_s += succ == (Fb >= F_TH)
                    ok_f += abs(Fb - F) < 1e-12
    assert ok_s == n and ok_f == n, (ok_s, ok_f, n)
    return n


if __name__ == "__main__":
    n, w = test_bbpssw_equal()
    print(f"bbpssw mode == qunet_tqe on {n} trial-policy pairs (max |dF| {w:.1e}), profiles and viable counts equal")
    print(f"dejmps vector oracle == brute force on {test_dejmps_oracle()} realisations (success and fidelity)")
    print("all qunet_bd tests passed")
