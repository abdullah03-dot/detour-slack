"""qunet_bd.py -- the simulator of qunet_tqe.py for Bell-diagonal links (DEJMPS).

qunet_tqe.py represents every purified link by one Werner parameter w and a path by
S = sum log w. With DEJMPS the purified links are Bell-diagonal but not Werner, so a
link is represented by its three Pauli correlations c = (c_x, c_y, c_z) (belldiag.py)
and a path by the three sums S_j = sum log c_j. Everything else -- the network
realisations (same random draws), storage time, swap failures, routers -- is
inherited unchanged, so a DEJMPS trial and a BBPSSW trial with the same seed route on
the same network. With scheme = "bbpssw" this module reproduces qunet_tqe.py exactly
(checked in test_qunet_bd.py).

The exact oracle searches hop-layered Pareto labels (S_x, S_y, S_z, D): the delivered
fidelity increases in every S_j (all correlations of usable links are positive, which
is asserted) and decreases in D, so a dominated label can be dropped.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

import belldiag as BD
from qunet_tqe import F_TH, Physics, Realisation, Router, Topology


class PhysicsBD(Physics):
    """Physics with a purification scheme: "bbpssw" (twirled, Werner) or "dejmps"."""

    def __init__(self, scheme: str = "dejmps", **kw):
        super().__init__(**kw)
        if self.eps_gate > 0:
            raise NotImplementedError("gate error is covered by the discrete-event study only")
        self.scheme = scheme
        self._cache: Dict[float, Tuple[Tuple[float, float, float], float]] = {}

    def link(self, F_raw: float):
        """(correlations, expected raw pairs) of a purified link."""
        if F_raw not in self._cache:
            v, n = BD.purify(F_raw, self.rounds, self.scheme)
            self._cache[F_raw] = (BD.corr(v), n)
        return self._cache[F_raw]

    def t_purify(self) -> float:
        if self._t_pur is None:
            if not math.isfinite(self.gen_rate) or self.rounds == 0:
                self._t_pur = 0.0
            else:
                self._t_pur = self.link(self.clean_F(math.sqrt(2.0)))[1] / self.gen_rate
        return self._t_pur

    def e2e_vec(self, S: Sequence[float], h: int, D: float) -> float:
        lam = self.lam_swap ** (h - 1)
        c = tuple(lam * math.exp(s) for s in S)
        return BD.fid(BD.decay(c, self.kappa * D + self.t_purify(), self.memory, self.T2))


class RealisationBD(Realisation):
    def __init__(self, topo: Topology, phys: PhysicsBD, seed: int, clean: bool = False, max_swaps: int = 64):
        super().__init__(topo, phys, seed, clean=clean, max_swaps=max_swaps)
        C = np.array([phys.link(float(f))[0] for f in self.raw])
        assert np.all(C > 0), "a purified link has a non-positive correlation"
        self.logc = np.log(C)
        self.pur = np.array([BD.fid(tuple(c)) for c in C])
        # routers that use purified link quality (dijkstra_w) see -log F of the purified link
        self.logw = np.log((4.0 * self.pur - 1.0) / 3.0)

    def evaluate(self, path: List[int]) -> Tuple[float, bool, int]:
        h = len(path) - 1
        if h <= 0:
            return 0.0, False, 0
        t = self.topo
        S, D = np.zeros(3), 0.0
        for i in range(h):
            a, b = path[i], path[i + 1]
            e = t.eid[(a, b) if a < b else (b, a)]
            S += self.logc[e]
            D += t.elen[e]
        if h - 1 > 0 and np.any(self.swap_u[: h - 1] < self.phys.p_swap_fail):
            return 0.25, False, h
        F = self.phys.e2e_vec(S, h, D)
        return F, F >= F_TH, h


def _pareto_insert(lst, cand, keyS=4):
    """Insert cand = (Sx, Sy, Sz, D, payload) into a Pareto list (max S_j, min D)."""
    for L in lst:
        if L[0] >= cand[0] and L[1] >= cand[1] and L[2] >= cand[2] and L[3] <= cand[3]:
            return lst
    keep = [L for L in lst if not (cand[0] >= L[0] and cand[1] >= L[1] and cand[2] >= L[2] and cand[3] <= L[3])]
    keep.append(cand)
    return keep


class RouterBD(Router):
    def oracle(self, h_max: Optional[int] = None):
        R, t, ph = self.R, self.t, self.R.phys
        src, dst = self.src, self.dst
        cmax = R.logc.max(axis=0)
        dmin = min(t.elen)
        h0 = t.hops_to(dst)[src]
        if h_max is None:
            h_max = h0
            while True:
                hh = h_max + 1
                if ph.e2e_vec(hh * cmax, hh, hh * dmin) < F_TH or hh > h0 + 24:
                    break
                h_max = hh
        best = (-1.0, None, False)
        layer = {src: [(0.0, 0.0, 0.0, 0.0, (src,))]}
        fail_prefix = np.cumsum(R.swap_u < ph.p_swap_fail)
        hop_rem = t.hops_to(dst)
        for h in range(1, h_max + 1):
            nxt: Dict[int, list] = {}
            for u, labels in layer.items():
                for v in t.adj[u]:
                    if h + hop_rem[v] > h_max:
                        continue
                    e = t.eid[(u, v) if u < v else (v, u)]
                    lc, le = R.logc[e], t.elen[e]
                    for (a, b, c, D, p) in labels:
                        nxt[v] = _pareto_insert(nxt.get(v, []), (a + lc[0], b + lc[1], c + lc[2], D + le, p + (v,)))
            if dst in nxt:
                swaps_ok = (h - 1 == 0) or fail_prefix[h - 2] == 0
                for (a, b, c, D, p) in nxt[dst]:
                    F = ph.e2e_vec((a, b, c), h, D)
                    if swaps_ok and F > best[0]:
                        best = (F, list(p), F >= F_TH)
                del nxt[dst]
            layer = nxt
        if best[1] is None:
            return [], 0.0, False
        return best[1], best[0], best[2]


def run_trial(topo: Topology, phys: PhysicsBD, src: int, dst: int, seed: int,
              policies: Sequence[str], router_kw: Optional[dict] = None) -> Dict[str, Tuple[float, bool, int]]:
    R = RealisationBD(topo, phys, seed)
    rt = RouterBD(R, src, dst, **(router_kw or {}))
    out = {}
    for pol in policies:
        if pol == "oracle":
            p, F, ok = rt.oracle()
            out[pol] = (F, ok, len(p) - 1 if p else 0)
        else:
            path = rt.route(pol)
            out[pol] = (0.0, False, 0) if (not path or path[-1] != dst) else R.evaluate(path)
    return out


def clean_profile(topo: Topology, phys: PhysicsBD, src: int, dst: int, extra: int) -> Dict[int, float]:
    """Best clean-path fidelity for each hop count h*..h*+extra (exact enumeration of
    simple paths, vector Pareto fronts)."""
    R = RealisationBD(topo, phys, seed=0, clean=True)
    t = topo
    hop_rem = t.hops_to(dst)
    h0 = hop_rem[src]
    hmax = h0 + extra
    fronts: Dict[int, list] = {}
    vis = [False] * t.n
    vis[src] = True

    def dfs(u, h, a, b, c, D):
        if u == dst:
            fronts[h] = _pareto_insert(fronts.get(h, []), (a, b, c, D, None))
            return
        for v in t.adj[u]:
            if vis[v] or h + 1 + hop_rem[v] > hmax:
                continue
            e = t.eid[(u, v) if u < v else (v, u)]
            lc = R.logc[e]
            vis[v] = True
            dfs(v, h + 1, a + lc[0], b + lc[1], c + lc[2], D + t.elen[e])
            vis[v] = False

    dfs(src, 0, 0.0, 0.0, 0.0, 0.0)
    return {h: max(phys.e2e_vec(L[:3], h, L[3]) for L in fr) for h, fr in sorted(fronts.items())}


def viable_paths(topo: Topology, phys: PhysicsBD, src: int, dst: int, cap: int = 100000):
    """Number of simple paths whose all-clean delivered fidelity meets F_TH (capped)."""
    R = RealisationBD(topo, phys, seed=0, clean=True)
    t = topo
    hop_rem = t.hops_to(dst)
    cbest = R.logc.max(axis=0)
    dmin = min(t.elen)
    vis = [False] * t.n
    vis[src] = True
    count, by_h = 0, {}

    def ub(S, D, h, rem):
        return phys.e2e_vec(S + rem * cbest, h + rem, D + rem * dmin)

    def dfs(u, h, S, D):
        nonlocal count
        if count >= cap:
            return
        if u == dst:
            if phys.e2e_vec(S, h, D) >= F_TH:
                count += 1
                by_h[h] = by_h.get(h, 0) + 1
            return
        for v in t.adj[u]:
            if vis[v]:
                continue
            e = t.eid[(u, v) if u < v else (v, u)]
            S2, D2 = S + R.logc[e], D + t.elen[e]
            if ub(S2, D2, h + 1, hop_rem[v]) < F_TH:
                continue
            vis[v] = True
            dfs(v, h + 1, S2, D2)
            vis[v] = False

    if ub(np.zeros(3), 0.0, 0, hop_rem[src]) >= F_TH:
        dfs(src, 0, np.zeros(3), 0.0)
    return count, by_h
