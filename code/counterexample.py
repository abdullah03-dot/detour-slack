"""counterexample.py -- Dijkstra on -log(raw F) is not optimal for F_e2e in general.

A five-node graph in the paper's own model (all links clean, p = 5%, r = 3):
  path A: S - X - T            (two long links)
  path B: S - Y1 - Y2 - T      (three short links)
Dijkstra on raw fidelities prefers the two-hop path; the oracle prefers the
three-hop path, because F_e2e charges link length (memory wait) far more than
the raw-fidelity product does. The search below finds the smallest long-link
length at which the two disagree, at the default T2 and at a short T2.
Writes results_tqe/counterexample.json.
"""
import json
import math

import numpy as np

from qunet_tqe import Physics, Realisation, Router, Topology


def build(L_long: float, L_short: float) -> Topology:
    """S=0, X=1, T=2, Y1=3, Y2=4, built from an explicit edge-length table
    (no embedding is needed: only lengths enter the model)."""
    t = Topology.__new__(Topology)
    t.coords = np.zeros((5, 2))
    t.n = 5
    t.grid_n = None
    t.edges = [(0, 1), (1, 2), (0, 3), (3, 4), (2, 4)]
    t.eid = {e: i for i, e in enumerate(t.edges)}
    t.elen = [L_long, L_long, L_short, L_short, L_short]
    t.adj = [[] for _ in range(5)]
    for a, b in t.edges:
        t.adj[a].append(b)
        t.adj[b].append(a)
    t.median_len = float(np.median(t.elen))
    t._hop_cache = {}
    return t


def evaluate(L_long, L_short, T2):
    topo = build(L_long, L_short)
    ph = Physics(rounds=3, T2=T2)
    R = Realisation(topo, ph, seed=0, clean=True)
    R.swap_u[:] = 1.0                       # no swap failures
    A, B = [0, 1, 2], [0, 3, 4, 2]
    FA, okA, _ = R.evaluate(A)
    FB, okB, _ = R.evaluate(B)
    rawA = -sum(math.log(R.F_raw(u, v)) for u, v in zip(A, A[1:]))
    rawB = -sum(math.log(R.F_raw(u, v)) for u, v in zip(B, B[1:]))
    return dict(L_long=L_long, L_short=L_short, T2=T2, FA=FA, FB=FB, okA=bool(okA), okB=bool(okB),
                costA=rawA, costB=rawB, dijkstra_picks="A" if rawA < rawB else "B",
                oracle_picks="A" if FA >= FB else "B")


out = {}
for T2, L_short in [(0.1, 1.1), (0.02, 0.5)]:
    found = None
    for L in np.arange(1.0, 20.0, 0.05):
        e = evaluate(float(L), L_short, T2)
        if e["dijkstra_picks"] == "A" and e["oracle_picks"] == "B" and e["okB"] and not e["okA"]:
            found = e
            break
    out[f"T2_{T2:g}"] = found
    print(T2, found)
json.dump(out, open("results_tqe/counterexample.json", "w"), indent=1)
