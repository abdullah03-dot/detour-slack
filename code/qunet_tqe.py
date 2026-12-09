"""
qunet_tqe.py
-----------------------------------------------------------------------------
Quantum network routing simulator.

  * Purification: the BBPSSW recurrence for Werner states (Bennett et al. 1996),
    verified against an exact density-matrix simulation (validate_physics.py).
  * Entanglement swapping composes Werner parameters exactly:
        w_i = (4F_i - 1)/3,   w_e2e = lambda_s^(h-1) * prod w_i,   F_e2e = (1 + 3 w_e2e)/4.
  * A failed swap (prob. 0.005, heralded) fails the attempt.
  * Every network realisation (all link fidelities + swap-failure draws) is sampled
    once per trial, before routing, so every policy routes on the same network
    (common random numbers).
  * "full" = alpha + M (the paper's PG router); "full_t" adds the trajectory term T.
  * Exact oracle router: maximises end-to-end fidelity over all paths (hop-layered
    Pareto label search). Dijkstra(-log F) is not optimal for this objective.
  * Diagnostic ablations (beta_only, cheb_only); grids and geometric topologies.

PHYSICAL MODEL
  Link generation : F0 = 0.96 exp(-d / L_att),  L_att = 100 km
  Noisy link prob : p_n(d) = min(q d, 0.20)      (d in km; q = noisy_rate, defaults to p)
  Noisy link F    : U(0.30, 0.55)   (rescue experiments: U(0.50, 0.90))
  Clean link F    : (1 - p) F0 + p/4
  Purification    : r rounds BBPSSW per link (Werner recurrence), no gain if F<=1/2;
                    with eps_gate > 0 a density-matrix round for F >= 0.6, the ideal
                    recurrence (an upper bound) below 0.6 (noisy links only)
  Swap            : Werner composition, lambda_s = 0.995, heralded failure 0.005 per
                    swap, drawn per swap position (route-independent)
  Storage         : t = kappa D + C_r / R  (R = gen_rate, default inf)
  Memory          : "half"  F -> 1/2 + (F - 1/2) exp(-t / T2)   (default)
                    "depol2" / "deph2": per-qubit depolarizing / dephasing of both memories
                    kappa = 2 ms/km of path length, T2 = 0.1 s
  Success         : F_e2e >= 0.8
"""
from __future__ import annotations

import heapq
import math
from collections import deque
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

F_TH = 0.8

# ---------------------------------------------------------------------------
# Physics primitives
# ---------------------------------------------------------------------------


def bbpssw_round(F: float) -> Tuple[float, float]:
    """One BBPSSW round on two Werner pairs of fidelity F.
    Returns (F_out, P_success). Exact for Werner inputs (twirled)."""
    e = (1.0 - F) / 3.0
    p = F * F + 2.0 * F * e + 5.0 * e * e
    return (F * F + e * e) / p, p


def purify(F: float, rounds: int) -> float:
    for _ in range(rounds):
        if F <= 0.5:
            break
        F, _ = bbpssw_round(F)
    return F


def purify_cost(F: float, rounds: int) -> Tuple[float, float]:
    """Expected raw pairs consumed per output pair (nested recurrence) and the
    output fidelity. N_0 = 1, N_r = 2 N_{r-1} / P_r."""
    n = 1.0
    for _ in range(rounds):
        if F <= 0.5:
            break
        F, p = bbpssw_round(F)
        n = 2.0 * n / p
    return n, F


from functools import lru_cache


@lru_cache(maxsize=4096)
def noisy_purify_round(F: float, eps: float) -> float:
    """Exact density-matrix BBPSSW round (Werner inputs, bilateral CNOTs each
    followed by a two-qubit depolarising channel of strength eps, coincidence
    post-selection, re-twirl). Qubit order A1 B1 A2 B2."""
    from functools import reduce
    k = lambda bits: np.eye(16)[int("".join(map(str, bits)), 2)] if len(bits) == 4 else np.eye(4)[int("".join(map(str, bits)), 2)]
    phi = (np.eye(4)[0] + np.eye(4)[3]) / np.sqrt(2)
    others = [(np.eye(4)[1] - np.eye(4)[2]) / np.sqrt(2), (np.eye(4)[1] + np.eye(4)[2]) / np.sqrt(2),
              (np.eye(4)[0] - np.eye(4)[3]) / np.sqrt(2)]
    W = F * np.outer(phi, phi) + (1 - F) / 3 * sum(np.outer(o, o) for o in others)
    rho = np.kron(W, W)
    I2, X = np.eye(2), np.array([[0., 1.], [1., 0.]])
    Z = np.diag([1., -1.]); Y = 1j * X @ Z
    P0, P1 = np.diag([1., 0.]), np.diag([0., 1.])
    kr = lambda *o: reduce(np.kron, o)
    def cnot(c, t):
        a = [I2] * 4; a[c] = P0; b = [I2] * 4; b[c] = P1; b[t] = X
        return kr(*a) + kr(*b)
    paulis = [I2, X, Y, Z]
    for c, t in [(0, 2), (1, 3)]:
        U = cnot(c, t); rho = U @ rho @ U.conj().T
        if eps > 0:
            acc = (1 - eps) * rho
            for a in paulis:
                for b in paulis:
                    ops = [I2] * 4; ops[c] = a; ops[t] = b; V = kr(*ops)
                    acc = acc + eps / 16 * V @ rho @ V.conj().T
            rho = acc
    keep = kr(I2, I2, P0, P0) + kr(I2, I2, P1, P1)
    rho = keep @ rho @ keep
    rho = rho / np.real(np.trace(rho))
    r = rho.reshape(4, 4, 4, 4)
    r1 = np.einsum("ijkj->ik", r)
    return float(np.real(phi @ r1 @ phi))


def werner_w(F: float) -> float:
    return (4.0 * F - 1.0) / 3.0


class Physics:
    def __init__(self, noise: float = 0.05, rounds: int = 3,
                 att_len: float = 100.0, T2: float = 0.1, kappa: float = 0.002,
                 lam_swap: float = 0.995, p_swap_fail: float = 0.005,
                 f_max: float = 0.96, noisy_lo: float = 0.30, noisy_hi: float = 0.55,
                 p_cap: float = 0.20, eps_gate: float = 0.0,
                 noisy_rate: float = None, gen_rate: float = math.inf,
                 memory: str = "half", link_model: str = "bimodal", p_cv: float = 1.0):
        # noise      : depolarising strength p applied to every generated pair
        # noisy_rate : per-km probability that a link is noisy (defaults to p,
        #              the default coupling; decoupled sweeps
        #              set it separately)
        # gen_rate   : raw-pair generation rate per link (Hz). Purification of a
        #              link then takes N_r / gen_rate seconds (N_r = expected raw
        #              pairs per purified pair); links purify in parallel, so the
        #              slowest clean link sets the extra storage time of every
        #              path. math.inf = instantaneous purification (original model).
        # memory     : "half"   F -> 1/2 + (F-1/2) e^{-t/T2}   (original model)
        #              "depol2" both stored qubits depolarise, w -> w e^{-2t/T2}
        #                       (Werner-preserving, asymptote F = 1/4)
        #              "deph2"  both stored qubits dephase; Werner-projected
        #                       fidelity of the resulting Bell-diagonal state
        self.noise, self.rounds = noise, rounds
        self.att_len, self.T2, self.kappa = att_len, T2, kappa
        self.lam_swap, self.p_swap_fail = lam_swap, p_swap_fail
        self.f_max, self.noisy_lo, self.noisy_hi, self.p_cap = f_max, noisy_lo, noisy_hi, p_cap
        self.eps_gate = eps_gate
        self.noisy_rate = noise if noisy_rate is None else noisy_rate
        self.gen_rate = gen_rate
        self.memory = memory
        # link_model: "bimodal" (clean, or noisy with probability p_n(d)) or "continuous"
        #             (every link's depolarizing strength drawn from a gamma distribution
        #             with mean p = noise and coefficient of variation p_cv; no noisy links)
        self.link_model, self.p_cv = link_model, p_cv
        self._t_pur = None

    def purify(self, F: float) -> float:
        """r rounds of BBPSSW. With eps_gate > 0 the exact density-matrix round
        with two-qubit depolarising noise on each bilateral CNOT is used
        (noisy_purify_round). For F < 0.6 (noisy links, which never become
        usable) the ideal recurrence is used as an upper bound."""
        if self.eps_gate <= 0.0 or F < 0.6:
            return purify(F, self.rounds)
        for _ in range(self.rounds):
            F = noisy_purify_round(round(F, 10), self.eps_gate)
        return F

    def clean_F(self, d: float) -> float:
        """Generated pair F0(d) followed by a depolarising channel of strength p:
        F = (1-p) F0 + p/4."""
        F0 = self.f_max * math.exp(-d / self.att_len)
        return F0 * (1.0 - self.noise) + self.noise / 4.0

    def p_noisy(self, d: float) -> float:
        return min(self.noisy_rate * d, self.p_cap)

    def t_purify(self) -> float:
        """Extra storage time caused by purification: expected raw pairs per
        purified pair on the slowest clean link type (diagonal, sqrt 2 km on
        the grid) divided by the generation rate. 0 for gen_rate = inf."""
        if self._t_pur is None:
            if not math.isfinite(self.gen_rate) or self.rounds == 0:
                self._t_pur = 0.0
            else:
                n, _ = purify_cost(self.clean_F(math.sqrt(2.0)), self.rounds)
                self._t_pur = n / self.gen_rate
        return self._t_pur

    def decay(self, F: float, t: float) -> float:
        """Memory decoherence of an end-to-end pair stored for time t."""
        if self.memory == "half":
            return 0.5 + (F - 0.5) * math.exp(-t / self.T2)
        if self.memory == "depol2":
            w = (4.0 * F - 1.0) / 3.0
            return (1.0 + 3.0 * w * math.exp(-2.0 * t / self.T2)) / 4.0
        if self.memory == "deph2":
            e = math.exp(-2.0 * t / self.T2)   # two dephasing qubits compose
            return F * (1.0 + e) / 2.0 + (1.0 - F) * (1.0 - e) / 6.0
        raise ValueError(self.memory)

    def e2e(self, S: float, h: int, D: float) -> float:
        """End-to-end fidelity from S = sum log w_i (purified), h hops, D km.
        Storage time t = kappa * D + t_purify()."""
        w = (self.lam_swap ** (h - 1)) * math.exp(S)
        F = (1.0 + 3.0 * w) / 4.0
        return self.decay(F, self.kappa * D + self.t_purify())


# ---------------------------------------------------------------------------
# Topology
# ---------------------------------------------------------------------------


class Topology:
    """Undirected graph with node coordinates (km) and edge lengths (km)."""

    def __init__(self, coords: np.ndarray, edges: Sequence[Tuple[int, int]],
                 grid_n: Optional[int] = None):
        self.coords = np.asarray(coords, float)
        self.n = len(self.coords)
        self.grid_n = grid_n
        self.edges: List[Tuple[int, int]] = []
        self.eid: Dict[Tuple[int, int], int] = {}
        self.adj: List[List[int]] = [[] for _ in range(self.n)]
        self.elen: List[float] = []
        for u, v in edges:
            a, b = (u, v) if u < v else (v, u)
            if (a, b) in self.eid or a == b:
                continue
            self.eid[(a, b)] = len(self.edges)
            self.edges.append((a, b))
            self.elen.append(float(np.linalg.norm(self.coords[a] - self.coords[b])))
            self.adj[u].append(v)
            self.adj[v].append(u)
        self.median_len = float(np.median(self.elen)) if self.elen else 1.0
        self._hop_cache: Dict[int, List[int]] = {}

    # -- constructors
    @classmethod
    def grid(cls, N: int, spacing: float = 1.0) -> "Topology":
        coords = np.array([(r * spacing, c * spacing) for r in range(N) for c in range(N)])
        edges = []
        for r in range(N):
            for c in range(N):
                u = r * N + c
                for dr, dc in [(0, 1), (1, 0), (0, -1), (-1, 0), (1, 1), (1, -1), (-1, 1), (-1, -1)]:
                    rr, cc = r + dr, c + dc
                    if 0 <= rr < N and 0 <= cc < N:
                        edges.append((u, rr * N + cc))
        # fixed neighbour order (it fixes BFS tie-breaking)
        t = cls.__new__(cls)
        t.coords = coords
        t.n = N * N
        t.grid_n = N
        t.edges, t.eid, t.elen = [], {}, []
        t.adj = [[] for _ in range(t.n)]
        for u, v in edges:
            t.adj[u].append(v)
            a, b = (u, v) if u < v else (v, u)
            if (a, b) not in t.eid:
                t.eid[(a, b)] = len(t.edges)
                t.edges.append((a, b))
                t.elen.append(float(np.linalg.norm(coords[a] - coords[b])))
        t.median_len = float(np.median(t.elen))
        t._hop_cache = {}
        return t

    @classmethod
    def geometric(cls, n_nodes: int, side_km: float, radius_km: float, seed: int) -> "Topology":
        """Random geometric graph, made connected by nearest-component links."""
        rng = np.random.RandomState(seed)
        coords = rng.uniform(0, side_km, size=(n_nodes, 2))
        edges = []
        for i in range(n_nodes):
            for j in range(i + 1, n_nodes):
                if np.linalg.norm(coords[i] - coords[j]) <= radius_km:
                    edges.append((i, j))
        t = cls(coords, edges)
        # connect components greedily (shortest inter-component link)
        while True:
            comp = t._components()
            if len(comp) == 1:
                break
            a = comp[0]
            best = None
            for i in a:
                for j in range(n_nodes):
                    if j in a:
                        continue
                    d = np.linalg.norm(coords[i] - coords[j])
                    if best is None or d < best[0]:
                        best = (d, i, j)
            edges.append((best[1], best[2]))
            t = cls(coords, edges)
        return t

    def _components(self) -> List[set]:
        seen, comps = set(), []
        for s in range(self.n):
            if s in seen:
                continue
            c, q = {s}, deque([s])
            seen.add(s)
            while q:
                u = q.popleft()
                for v in self.adj[u]:
                    if v not in seen:
                        seen.add(v)
                        c.add(v)
                        q.append(v)
            comps.append(c)
        return comps

    # -- metrics
    def hops_to(self, dst: int) -> List[int]:
        if dst not in self._hop_cache:
            dist = [10 ** 9] * self.n
            dist[dst] = 0
            q = deque([dst])
            while q:
                u = q.popleft()
                for v in self.adj[u]:
                    if dist[v] > dist[u] + 1:
                        dist[v] = dist[u] + 1
                        q.append(v)
            self._hop_cache[dst] = dist
        return self._hop_cache[dst]

    def manhattan(self, a: int, b: int) -> float:
        if self.grid_n is not None:
            N = self.grid_n
            return abs(a // N - b // N) + abs(a % N - b % N)
        return float(np.linalg.norm(self.coords[a] - self.coords[b])) / self.median_len

    def chebyshev(self, a: int, b: int) -> float:
        if self.grid_n is not None:
            N = self.grid_n
            return max(abs(a // N - b // N), abs(a % N - b % N))
        return float(self.hops_to(b)[a])

    def elength(self, u: int, v: int) -> float:
        return self.elen[self.eid[(u, v) if u < v else (v, u)]]


# ---------------------------------------------------------------------------
# One network realisation (sampled once, shared by all policies)
# ---------------------------------------------------------------------------


class Realisation:
    def __init__(self, topo: Topology, phys: Physics, seed: int, clean: bool = False,
                 max_swaps: int = 64):
        rng = np.random.RandomState(seed)
        m = len(topo.edges)
        u_noisy = rng.random_sample(m)
        u_val = rng.uniform(phys.noisy_lo, phys.noisy_hi, size=m)
        self.swap_u = rng.random_sample(max_swaps)
        self.raw = np.empty(m)
        if getattr(phys, "link_model", "bimodal") == "continuous" and not clean:
            k = 1.0 / phys.p_cv ** 2
            pe = np.minimum(rng.gamma(k, phys.noise / k, size=m), 1.0)
            for e in range(m):
                F0 = phys.f_max * math.exp(-topo.elen[e] / phys.att_len)
                self.raw[e] = (1.0 - pe[e]) * F0 + pe[e] / 4.0
        else:
            for e in range(m):
                d = topo.elen[e]
                if (not clean) and u_noisy[e] < phys.p_noisy(d):
                    self.raw[e] = u_val[e]
                else:
                    self.raw[e] = phys.clean_F(d)
        # purified fidelities and Werner logs (cache by value: clean links share values)
        cache: Dict[float, float] = {}
        pur = []
        for f in self.raw:
            f = float(f)
            if f not in cache:
                cache[f] = phys.purify(f)
            pur.append(cache[f])
        self.pur = np.array(pur)
        w = (4.0 * self.pur - 1.0) / 3.0
        self.logw = np.log(np.maximum(w, 1e-300))
        self.topo, self.phys = topo, phys

    def F_raw(self, u: int, v: int) -> float:
        return float(self.raw[self.topo.eid[(u, v) if u < v else (v, u)]])

    def evaluate(self, path: List[int]) -> Tuple[float, bool, int]:
        """(end-to-end fidelity, success, hops) for a path."""
        h = len(path) - 1
        if h <= 0:
            return 0.0, False, 0
        t = self.topo
        S, D = 0.0, 0.0
        for i in range(h):
            a, b = path[i], path[i + 1]
            e = t.eid[(a, b) if a < b else (b, a)]
            S += self.logw[e]
            D += t.elen[e]
        if h - 1 > 0 and np.any(self.swap_u[: h - 1] < self.phys.p_swap_fail):
            return 0.25, False, h
        F = self.phys.e2e(S, h, D)
        return F, F >= F_TH, h


# ---------------------------------------------------------------------------
# Routing policies
# ---------------------------------------------------------------------------

# (use_alpha, use_M, use_T, beta_override, distance_metric)
ABLATION = {
    "baseline":  (False, False, False, 1.0, "man"),   # F^3/d, the prior heuristic
    "beta_only": (False, False, False, None, "man"),
    "alpha_only": (True, False, False, None, "man"),
    "m_only":    (False, True, False, None, "man"),
    "t_only":    (False, False, True, None, "man"),
    "alpha_m":   (True, True, False, None, "man"),
    "alpha_t":   (True, False, True, None, "man"),
    "m_t":       (False, True, True, None, "man"),
    "full":      (True, True, False, None, "man"),    # the PG router: alpha + M
    "full_t":    (True, True, True, None, "man"),     # full router plus trajectory term T
    "cheb_only": (False, False, False, None, "cheb"),
    # full with TOPOLOGICAL (hop) distance in the denominator: on grids this is
    # Chebyshev distance; on general graphs the BFS hop count. Avoids the
    # "void" failure of geometric greedy routing on irregular topologies.
    "full_hop":  (True, True, False, None, "cheb"),
}

ETA_DET = 0.85
ALPHA_DB = 0.2


def p_gen(d_km: float) -> float:
    return ETA_DET ** 2 * 10 ** (-ALPHA_DB * d_km / 10)


class Router:
    def __init__(self, R: Realisation, src: int, dst: int,
                 alpha_base=3.0, k_alpha=2.0, alpha_max=6.0, beta=0.75,
                 tau_mem=15.0, gamma=0.1, queue_floor=0.3, queue_coef=0.3,
                 queues: Optional[List[int]] = None):
        self.R, self.t, self.src, self.dst = R, R.topo, src, dst
        self.alpha_base, self.k_alpha, self.alpha_max = alpha_base, k_alpha, alpha_max
        self.beta, self.tau_mem, self.gamma = beta, tau_mem, gamma
        self.queue_floor, self.queue_coef = queue_floor, queue_coef
        self.queues = queues

    # -- baselines
    def bfs(self) -> List[int]:
        """Minimum hop count; ties broken by total length (km)."""
        if self.t.grid_n is None:
            return self._dijkstra(lambda u, v: 1.0 + 1e-3 * self.t.elength(u, v))
        return self._bfs_plain()

    def _bfs_plain(self) -> List[int]:
        src, dst, adj = self.src, self.dst, self.t.adj
        prev = {src: None}
        q = deque([src])
        while q:
            u = q.popleft()
            if u == dst:
                break
            for v in adj[u]:
                if v not in prev:
                    prev[v] = u
                    q.append(v)
        if dst not in prev:
            return []
        p, c = [], dst
        while c is not None:
            p.append(c)
            c = prev[c]
        return p[::-1]

    def greedy_fid(self) -> List[int]:
        cur, path, vis = self.src, [self.src], {self.src}
        while cur != self.dst:
            c = [n for n in self.t.adj[cur] if n not in vis]
            if not c:
                break
            nxt = max(c, key=lambda n: self.R.F_raw(cur, n))
            path.append(nxt)
            vis.add(nxt)
            cur = nxt
        return path

    def _dijkstra(self, wfun) -> List[int]:
        n = self.t.n
        g = [math.inf] * n
        pre = [-1] * n
        g[self.src] = 0.0
        heap = [(0.0, self.src)]
        done = [False] * n
        while heap:
            c, u = heapq.heappop(heap)
            if done[u]:
                continue
            done[u] = True
            if u == self.dst:
                break
            for v in self.t.adj[u]:
                nc = c + wfun(u, v)
                if nc < g[v]:
                    g[v], pre[v] = nc, u
                    heapq.heappush(heap, (nc, v))
        if g[self.dst] == math.inf:
            return self._bfs_plain()
        p, c = [], self.dst
        while c != -1:
            p.append(c)
            c = pre[c]
        return p[::-1]

    def dijkstra(self) -> List[int]:          # max product of RAW fidelities
        return self._dijkstra(lambda u, v: -math.log(max(self.R.F_raw(u, v), 1e-12)))

    def dijkstra_w(self) -> List[int]:        # max product of PURIFIED Werner params
        t, R = self.t, self.R
        return self._dijkstra(lambda u, v: -float(R.logw[t.eid[(u, v) if u < v else (v, u)]]))

    def qcast_ext(self) -> List[int]:         # Q-CAST EXT metric, width-1 path
        q = 1.0 - self.R.phys.p_swap_fail
        return self._dijkstra(lambda u, v: -math.log(p_gen(self.t.elength(u, v))) - math.log(q))

    def qcast_ext_f(self) -> List[int]:       # EXT x raw fidelity (fidelity-augmented)
        q = 1.0 - self.R.phys.p_swap_fail
        return self._dijkstra(lambda u, v: -math.log(p_gen(self.t.elength(u, v)) * max(self.R.F_raw(u, v), 1e-12))
                              - math.log(q))

    # -- the greedy multi-factor family
    def greedy(self, mode: str) -> List[int]:
        use_a, use_m, use_t, b_ov, metric = ABLATION[mode]
        t, dst = self.t, self.dst
        h_sd = t.chebyshev(self.src, dst)
        alpha = min(self.alpha_base + h_sd / 10.0 * self.k_alpha, self.alpha_max) if use_a else self.alpha_base
        beta = b_ov if b_ov is not None else self.beta
        dist = t.manhattan if metric == "man" else t.chebyshev
        cur, path, vis = self.src, [self.src], {self.src}
        while cur != dst:
            best_s, best_n = -math.inf, None
            for n in t.adj[cur]:
                if n in vis:
                    continue
                F = self.R.F_raw(cur, n)
                d = dist(n, dst) + 0.1
                if self.queues is not None:
                    qbar = float(np.mean([self.queues[m] for m in t.adj[n]])) or self.queue_floor
                else:
                    qbar = self.queue_floor
                s = F ** alpha / (d ** beta + self.queue_coef * qbar)
                if use_m:
                    s *= math.exp(-(len(path) + t.chebyshev(n, dst)) / self.tau_mem)
                if use_t:
                    s *= 1.0 + self.gamma * max(0.0, t.manhattan(cur, dst) - t.manhattan(n, dst))
                if s > best_s:
                    best_s, best_n = s, n
            if best_n is None:
                break
            path.append(best_n)
            vis.add(best_n)
            cur = best_n
        return path

    # -- exact oracle
    def oracle(self, h_max: Optional[int] = None) -> Tuple[List[int], float, bool]:
        """Exact maximum end-to-end fidelity path among paths whose swaps all
        succeed under this realisation's swap draws. Hop-layered search with
        Pareto labels (S = sum log w, D = km) per node. Walks are allowed; a
        walk with a cycle is dominated by the path with the cycle removed, so
        the optimum is a simple path."""
        R, t, ph = self.R, self.t, self.R.phys
        src, dst = self.src, self.dst
        logw_max = float(np.max(R.logw))
        dmin = min(t.elen)
        h0 = t.hops_to(dst)[src]
        if h_max is None:
            h_max = h0
            while True:  # extend while an all-best-link path of h+1 hops could still pass
                hh = h_max + 1
                ub = ph.e2e(hh * logw_max, hh, hh * dmin)
                if ub < F_TH or hh > h0 + 12:
                    break
                h_max = hh
        best = (-1.0, None, False)
        layer: Dict[int, List[Tuple[float, float, Tuple[int, ...]]]] = {src: [(0.0, 0.0, (src,))]}
        fail_prefix = np.cumsum(R.swap_u < ph.p_swap_fail)
        hop_rem = t.hops_to(dst)
        for h in range(1, h_max + 1):
            nxt: Dict[int, List[Tuple[float, float, Tuple[int, ...]]]] = {}
            for u, labels in layer.items():
                for v in t.adj[u]:
                    if h + hop_rem[v] > h_max:
                        continue
                    e = t.eid[(u, v) if u < v else (v, u)]
                    lw, le = float(R.logw[e]), t.elen[e]
                    for (S, D, p) in labels:
                        cand = (S + lw, D + le, p + (v,))
                        lst = nxt.setdefault(v, [])
                        dominated = False
                        keep = []
                        for L in lst:
                            if L[0] >= cand[0] and L[1] <= cand[1]:
                                dominated = True
                                break
                            if not (cand[0] >= L[0] and cand[1] <= L[1]):
                                keep.append(L)
                        if not dominated:
                            keep.append(cand)
                            nxt[v] = keep
            if dst in nxt:
                swaps_ok = (h - 1 == 0) or fail_prefix[h - 2] == 0
                for (S, D, p) in nxt[dst]:
                    F = ph.e2e(S, h, D)
                    if swaps_ok and F > best[0]:
                        best = (F, list(p), F >= F_TH)
                del nxt[dst]
            layer = nxt
        if best[1] is None:
            return [], 0.0, False
        return best[1], best[0], best[2]

    def route(self, policy: str) -> List[int]:
        if policy == "shortest":
            return self.bfs()
        if policy == "highest_fidelity":
            return self.greedy_fid()
        if policy == "dijkstra":
            return self.dijkstra()
        if policy == "dijkstra_w":
            return self.dijkstra_w()
        if policy == "qcast_ext":
            return self.qcast_ext()
        if policy == "qcast_ext_f":
            return self.qcast_ext_f()
        if policy in ABLATION:
            return self.greedy(policy)
        raise ValueError(policy)


def run_trial(topo: Topology, phys: Physics, src: int, dst: int, seed: int,
              policies: Sequence[str], router_kw: Optional[dict] = None,
              users: int = 0) -> Dict[str, Tuple[float, bool, int]]:
    """One network realisation, every policy routes on it."""
    R = Realisation(topo, phys, seed)
    queues = None
    if users > 0:
        rng = np.random.RandomState(seed + 7_777_777)
        queues = [0] * topo.n
        others = [n for n in range(topo.n) if n not in (src, dst)]
        for _ in range(users):
            a = int(rng.choice(others))
            b = int(rng.choice([n for n in others if n != a]))
            for nd in Router(R, a, b).bfs():
                queues[nd] += int(rng.poisson(0.5))
    rt = Router(R, src, dst, queues=queues, **(router_kw or {}))
    out = {}
    for pol in policies:
        if pol == "oracle":
            p, F, ok = rt.oracle()
            out[pol] = (F, ok, len(p) - 1 if p else 0)
        else:
            path = rt.route(pol)
            if not path or path[-1] != dst:
                out[pol] = (0.0, False, 0)
            else:
                out[pol] = R.evaluate(path)
    return out


# ---------------------------------------------------------------------------
# Detour slack (analytic, from the all-clean network)
# ---------------------------------------------------------------------------


def clean_profile(topo: Topology, phys: Physics, src: int, dst: int, extra: int = 3) -> Dict[int, float]:
    """Best achievable end-to-end fidelity over SIMPLE paths with exactly h
    hops on the all-clean network, h = h*, ..., h*+extra (no swap failures).
    Exact: depth-first enumeration with the admissible prune
    depth + hops_remaining <= h* + extra."""
    R = Realisation(topo, phys, seed=0, clean=True)
    t = topo
    hop_rem = t.hops_to(dst)
    h0 = hop_rem[src]
    hmax = h0 + extra
    best: Dict[int, Tuple[float, float]] = {}   # h -> set of (S, D) Pareto front
    fronts: Dict[int, List[Tuple[float, float]]] = {}
    vis = [False] * t.n
    vis[src] = True

    def dfs(u: int, h: int, S: float, D: float):
        if u == dst:
            fr = fronts.setdefault(h, [])
            if not any(a >= S - 1e-15 and b <= D + 1e-15 for a, b in fr):
                fr[:] = [(a, b) for a, b in fr if not (S >= a and D <= b)] + [(S, D)]
            return
        for v in t.adj[u]:
            if vis[v] or h + 1 + hop_rem[v] > hmax:
                continue
            e = t.eid[(u, v) if u < v else (v, u)]
            vis[v] = True
            dfs(v, h + 1, S + float(R.logw[e]), D + t.elen[e])
            vis[v] = False

    dfs(src, 0, 0.0, 0.0)
    return {h: max(phys.e2e(S, h, D) for S, D in fr) for h, fr in sorted(fronts.items())}


def detour_slack(topo: Topology, phys: Physics, src: int, dst: int,
                 max_extra: int = 12) -> Tuple[int, Dict[int, float]]:
    """s = max k >= 0 such that the best clean (h*+k)-hop path meets F_TH;
    s = -1 if even the best min-hop clean path fails."""
    # No cap on s: extend the enumeration until the best clean path with one
    # more hop fails (F*(k) is decreasing in k; see Corollary 1). The original
    # study capped the enumeration at h*+3, which truncated s at 3.
    h0 = topo.hops_to(dst)[src]
    extra = 3
    while True:
        prof = clean_profile(topo, phys, src, dst, extra=extra)
        if prof.get(h0, 0.0) < F_TH:
            return -1, prof
        s = 0
        while prof.get(h0 + s + 1, 0.0) >= F_TH:
            s += 1
        if s < extra or extra >= max_extra:
            return s, prof
        extra += 2


def viable_paths(topo: Topology, phys: Physics, src: int, dst: int, cap: int = 100000) -> Tuple[int, Dict[int, int]]:
    """Number of simple paths whose ALL-CLEAN end-to-end fidelity meets F_TH
    (the set V of Proposition 1), and their count by hop number. Exact
    depth-first enumeration with an admissible fidelity bound: a partial path
    is extended only if completing it with the best link type over the
    minimum remaining hops could still reach F_TH."""
    R = Realisation(topo, phys, seed=0, clean=True)
    t = topo
    hop_rem = t.hops_to(dst)
    lw_best = float(np.max(R.logw))
    dmin = min(t.elen)
    vis = [False] * t.n
    vis[src] = True
    count, by_h = 0, {}

    def ub(S, D, h, rem):
        hh = h + rem
        return phys.e2e(S + rem * lw_best, hh, D + rem * dmin)

    def dfs(u, h, S, D):
        nonlocal count
        if count >= cap:
            return
        if u == dst:
            if phys.e2e(S, h, D) >= F_TH:
                count += 1
                by_h[h] = by_h.get(h, 0) + 1
            return
        for v in t.adj[u]:
            if vis[v]:
                continue
            e = t.eid[(u, v) if u < v else (v, u)]
            S2, D2 = S + float(R.logw[e]), D + t.elen[e]
            if ub(S2, D2, h + 1, hop_rem[v]) < F_TH:
                continue
            vis[v] = True
            dfs(v, h + 1, S2, D2)
            vis[v] = False

    if ub(0.0, 0.0, 0, hop_rem[src]) >= F_TH:
        dfs(src, 0, 0.0, 0.0)
    return count, by_h
