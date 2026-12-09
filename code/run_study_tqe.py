"""
run_study_tqe.py -- the single canonical experiment run for the TQE paper.

Every number, table and figure in the paper is generated from the output of
this script (results_tqe/study_tqe.json + results_tqe/trials/*.npz) by
make_figures.py / make_tables.py. Uses qunet_tqe.py.

Design: common random numbers. Trial t of every configuration uses seed
SEED0 + t; within a trial all policies route on one network realisation, so
policy comparisons are paired (McNemar exact test, paired-difference CI).

Usage:  python run_study_tqe.py [--workers N] [--quick]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import time
from multiprocessing import Pool, cpu_count
from typing import Dict, List

import numpy as np
from scipy import stats as sst

from qunet_tqe import (Physics, Router, Topology, detour_slack, run_trial,
                       viable_paths, F_TH, purify_cost)

SEED0 = 20260922
OUT = "results_tqe"

# ---------------------------------------------------------------------------
_TOPO_CACHE: Dict[tuple, Topology] = {}


def get_topo(spec: tuple) -> Topology:
    if spec not in _TOPO_CACHE:
        if spec[0] == "grid":
            _TOPO_CACHE[spec] = Topology.grid(spec[1])
        elif spec[0] == "geo":
            _, n, side, rad, seed = spec
            _TOPO_CACHE[spec] = Topology.geometric(n, side, rad, seed)
        else:
            raise ValueError(spec)
    return _TOPO_CACHE[spec]


def _work(job):
    cfg, t0, t1 = job
    topo = get_topo(tuple(cfg["topo"]))
    phys = Physics(**cfg.get("phys", {}))
    pols = cfg["policies"]
    succ = np.zeros((t1 - t0, len(pols)), dtype=bool)
    fid = np.zeros((t1 - t0, len(pols)))
    hops = np.zeros((t1 - t0, len(pols)), dtype=np.int16)
    for i, t in enumerate(range(t0, t1)):
        out = run_trial(topo, phys, cfg["src"], cfg["dst"], SEED0 + t, pols,
                        router_kw=cfg.get("router", {}), users=cfg.get("users", 0))
        for j, p in enumerate(pols):
            F, ok, h = out[p]
            succ[i, j], fid[i, j], hops[i, j] = ok, F, h
    return cfg["name"], t0, succ, fid, hops


def run_block(cfgs: List[dict], n: int, workers: int, label: str) -> Dict[str, dict]:
    chunk = max(50, n // (workers * 4))
    jobs = [(c, a, min(a + chunk, n)) for c in cfgs for a in range(0, n, chunk)]
    t0 = time.time()
    print(f"[{label}] {len(cfgs)} configs x {n} trials ({len(jobs)} jobs)", flush=True)
    res = {c["name"]: {"cfg": c, "succ": np.zeros((n, len(c["policies"])), bool),
                       "fid": np.zeros((n, len(c["policies"]))),
                       "hops": np.zeros((n, len(c["policies"])), np.int16)} for c in cfgs}
    with Pool(workers) as pool:
        for name, a, s, f, h in pool.imap_unordered(_work, jobs):
            res[name]["succ"][a:a + len(s)] = s
            res[name]["fid"][a:a + len(s)] = f
            res[name]["hops"][a:a + len(s)] = h
    print(f"[{label}] done in {time.time() - t0:.0f}s", flush=True)
    return res


# ---------------------------------------------------------------------------
# statistics


def wilson(k: int, n: int, z: float = 1.959964):
    if n == 0:
        return 0.0, 0.0
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    m = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - m), min(1.0, c + m)


def paired(a: np.ndarray, b: np.ndarray) -> dict:
    """a, b: success vectors on the same trials. Difference a - b."""
    n = len(a)
    b01 = int(np.sum(a & ~b))   # a succeeds, b fails
    b10 = int(np.sum(~a & b))
    diff = (b01 - b10) / n
    se = math.sqrt(max(b01 + b10 - (b01 - b10) ** 2 / n, 0.0)) / n
    nd = b01 + b10
    p = 1.0 if nd == 0 else float(min(1.0, 2 * sst.binom.cdf(min(b01, b10), nd, 0.5)))
    return {"diff_pp": 100 * diff, "ci_lo_pp": 100 * (diff - 1.959964 * se),
            "ci_hi_pp": 100 * (diff + 1.959964 * se), "a_only": b01, "b_only": b10,
            "mcnemar_p": p}


def summarise(res: Dict[str, dict], refs=("shortest",)) -> Dict[str, dict]:
    out = {}
    for name, r in res.items():
        cfg, S, F, H = r["cfg"], r["succ"], r["fid"], r["hops"]
        pols = cfg["policies"]
        n = S.shape[0]
        pol_stats = {}
        for j, p in enumerate(pols):
            k = int(S[:, j].sum())
            lo, hi = wilson(k, n)
            ok = H[:, j] > 0
            pol_stats[p] = {"n": n, "k": k, "sr": k / n, "sr_lo": lo, "sr_hi": hi,
                            "mean_F": float(F[ok, j].mean()) if ok.any() else 0.0,
                            "median_F": float(np.median(F[ok, j])) if ok.any() else 0.0,
                            "mean_hops": float(H[ok, j].mean()) if ok.any() else 0.0}
        comps = {}
        for ref in refs:
            if ref not in pols:
                continue
            jr = pols.index(ref)
            for j, p in enumerate(pols):
                if p != ref:
                    comps[f"{p}__vs__{ref}"] = paired(S[:, j], S[:, jr])
        if "oracle" in pols:
            jo = pols.index("oracle")
            for j, p in enumerate(pols):
                if p != "oracle":
                    comps[f"oracle__vs__{p}"] = paired(S[:, jo], S[:, j])
        out[name] = {"cfg": {k: v for k, v in cfg.items()}, "policies": pol_stats, "paired": comps}
    return out


def save_trials(res: Dict[str, dict], tag: str):
    os.makedirs(f"{OUT}/trials", exist_ok=True)
    np.savez_compressed(f"{OUT}/trials/{tag}.npz",
                        **{f"{k}__succ": v["succ"] for k, v in res.items()},
                        **{f"{k}__fid": v["fid"].astype(np.float32) for k, v in res.items()},
                        **{f"{k}__hops": v["hops"] for k, v in res.items()},
                        **{f"{k}__policies": np.array(v["cfg"]["policies"]) for k, v in res.items()})


def grid_cfg(name, N, pols, **phys):
    return {"name": name, "topo": ["grid", N], "src": 0, "dst": N * N - 1,
            "policies": pols, "phys": phys}


def slack_info(topo_spec, phys_kw, src, dst):
    topo, ph = get_topo(tuple(topo_spec)), Physics(**phys_kw)
    # grids: exact slack (no cap); geometric graphs: profile up to h*+3 only
    # (the heterogeneous study classifies cases by |V|, not by s)
    s, prof = detour_slack(topo, ph, src, dst, max_extra=12 if topo_spec[0] == "grid" else 3)
    m, byh = viable_paths(topo, ph, src, dst)
    return {"slack": s, "profile": {str(k): v for k, v in prof.items()}, "n_viable": m,
            "viable_by_h": {str(k): v for k, v in byh.items()},
            "h_star": topo.hops_to(dst)[src]}


# ---------------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=max(1, cpu_count()))
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    W = a.workers
    q = 0.1 if a.quick else 1.0
    N_MAIN, N_ABL, N_SWEEP, N_T2, N_HET = (int(q * x) for x in (2000, 5000, 2000, 1000, 1000))
    os.makedirs(OUT, exist_ok=True)
    path = f"{OUT}/study_tqe.json"
    study = json.load(open(path)) if os.path.exists(path) and a.only else {}
    study["meta"] = {"seed0": SEED0, "F_th": F_TH, "simulator": "qunet_tqe.py",
                     "n": {"main": N_MAIN, "ablation": N_ABL, "sweep": N_SWEEP, "t2": N_T2, "hetero": N_HET}}
    todo = set(a.only.split(",")) if a.only else {"E1", "E2", "E3", "E4", "E5", "E6", "E7", "E8", "E9", "E10", "E11", "E12", "E13"}

    CMP = ["shortest", "baseline", "full", "full_hop", "dijkstra", "dijkstra_w", "qcast_ext", "qcast_ext_f",
           "highest_fidelity", "oracle"]

    # E1 purification x routing (grid 4..8 x rounds 1..4)
    if "E1" in todo:
        cfgs = [grid_cfg(f"E1_g{N}_r{r}", N, CMP, rounds=r) for N in [4, 5, 6, 7, 8] for r in [1, 2, 3, 4, 5]]
        # n = 5000 (as the ablation) so the headline table and Fig. 5 share one estimate
        res = run_block(cfgs, N_ABL, W, "E1 purification x routing")
        save_trials(res, "E1")
        study["E1"] = summarise(res, refs=("shortest", "baseline"))
        for c in cfgs:
            study["E1"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])

    # E2 ablation (three configurations with s >= 1 under the corrected model)
    if "E2" in todo:
        ABL = ["shortest", "baseline", "beta_only", "alpha_only", "m_only", "t_only", "alpha_m",
               "alpha_t", "m_t", "full", "full_t", "cheb_only", "full_hop", "dijkstra", "dijkstra_w", "oracle"]
        cfgs = [grid_cfg("E2_g5_r3", 5, ABL, rounds=3),
                grid_cfg("E2_g4_r3", 4, ABL, rounds=3),
                grid_cfg("E2_g6_r4", 6, ABL, rounds=4)]
        res = run_block(cfgs[:1], N_ABL, W, "E2 ablation 5x5")
        res.update(run_block(cfgs[1:], N_MAIN, W, "E2 ablation 4x4/6x6"))
        save_trials(res, "E2")
        study["E2"] = summarise(res, refs=("shortest", "baseline"))
        for c in cfgs:
            study["E2"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])

    # E3 noise sweep
    if "E3" in todo:
        P = ["shortest", "baseline", "full", "dijkstra", "oracle"]
        cfgs = [grid_cfg(f"E3_g{N}_p{int(round(p * 100)):02d}", N, P, rounds=3, noise=p)
                for N in [4, 5, 6] for p in [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10]]
        res = run_block(cfgs, N_SWEEP, W, "E3 noise")
        save_trials(res, "E3")
        study["E3"] = summarise(res)
        for c in cfgs:
            study["E3"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])

    # E4 coherence-time design curve
    if "E4" in todo:
        P = ["shortest", "full", "oracle"]
        T2S = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]
        cfgs = [grid_cfg(f"E4_g{N}_r{r}_T{T2:g}", N, P, rounds=r, T2=T2)
                for N in [4, 5, 6, 7] for r in [1, 2, 3, 4] for T2 in T2S]
        res = run_block(cfgs, N_T2, W, "E4 coherence design curve")
        save_trials(res, "E4")
        study["E4"] = summarise(res)
        for c in cfgs:
            study["E4"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])

    # E5 heterogeneous geometric topologies
    if "E5" in todo:
        P = ["shortest", "baseline", "full", "full_hop", "dijkstra", "dijkstra_w", "oracle"]
        cfgs = []
        rng = np.random.RandomState(7)
        for ts in range(1, 7):
            spec = ("geo", 36, 5.0, 1.4, ts)
            topo = get_topo(spec)
            by_h: Dict[int, list] = {}
            for s in range(topo.n):
                hs = topo.hops_to(s)
                for d in range(s + 1, topo.n):
                    if 2 <= hs[d] <= 6:
                        by_h.setdefault(hs[d], []).append((s, d))
            chosen = []
            for h in sorted(by_h):
                pairs = by_h[h]
                idx = rng.choice(len(pairs), size=min(3, len(pairs)), replace=False)
                chosen += [pairs[i] for i in idx]
            for (s, d) in chosen:
                for r in [2, 3, 4]:
                    cfgs.append({"name": f"E5_t{ts}_{s}-{d}_r{r}", "topo": list(spec), "src": s, "dst": d,
                                 "policies": P, "phys": {"rounds": r}})
        res = run_block(cfgs, N_HET, W, "E5 heterogeneous")
        save_trials(res, "E5")
        study["E5"] = summarise(res)
        for c in cfgs:
            study["E5"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])
        study["E5_topologies"] = {}
        for ts in range(1, 7):
            t = get_topo(("geo", 36, 5.0, 1.4, ts))
            deg = [len(x) for x in t.adj]
            study["E5_topologies"][str(ts)] = {"n": t.n, "m": len(t.edges), "mean_deg": float(np.mean(deg)),
                                               "mean_len_km": float(np.mean(t.elen)),
                                               "min_len_km": float(np.min(t.elen)), "max_len_km": float(np.max(t.elen)),
                                               "coords": t.coords.tolist(), "edges": t.edges}

    # E6 sensitivity
    if "E6" in todo:
        sweeps = {"k_alpha": [0.5, 1.0, 1.5, 2.0, 2.5, 3.0], "tau_mem": [5.0, 10.0, 15.0, 20.0, 25.0, 30.0],
                  "beta": [0.5, 0.625, 0.75, 0.875, 1.0, 1.125], "gamma": [0.0, 0.05, 0.1, 0.15, 0.2, 0.25]}
        cfgs = []
        for prm, vals in sweeps.items():
            pol = "full_t" if prm == "gamma" else "full"
            for v in vals:
                c = grid_cfg(f"E6_{prm}_{v:g}", 5, ["shortest", pol], rounds=3)
                c["router"] = {prm: v}
                cfgs.append(c)
        res = run_block(cfgs, N_MAIN, W, "E6 sensitivity")
        save_trials(res, "E6")
        study["E6"] = summarise(res)

    # E7 attenuation-length robustness
    if "E7" in todo:
        cfgs = [grid_cfg(f"E7_g{N}_L{L}", N, ["shortest", "full", "oracle"], rounds=3, att_len=float(L))
                for N in [4, 5, 6] for L in [50, 100]]
        res = run_block(cfgs, N_MAIN, W, "E7 attenuation length")
        save_trials(res, "E7")
        study["E7"] = summarise(res)

    # E8 gate-noise sensitivity of the threshold
    if "E8" in todo:
        cfgs = [grid_cfg(f"E8_g5_r{r}_e{e:g}", 5, ["shortest", "full", "oracle"], rounds=r, eps_gate=e)
                for r in [3, 4] for e in [0.0, 0.001, 0.002, 0.005, 0.01]]
        res = run_block(cfgs, N_MAIN, W, "E8 gate noise")
        save_trials(res, "E8")
        study["E8"] = summarise(res)
        for c in cfgs:
            study["E8"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])

    # E9 background-load sensitivity of the congestion term (not resource contention)
    if "E9" in todo:
        cfgs = []
        for u in [0, 5, 10]:
            c = grid_cfg(f"E9_u{u}", 5, ["shortest", "baseline", "full", "oracle"], rounds=3)
            c["users"] = u
            cfgs.append(c)
        res = run_block(cfgs, N_MAIN, W, "E9 background load")
        save_trials(res, "E9")
        study["E9"] = summarise(res)

    # E10 rescuable noisy links: noisy raw fidelity U(0.50, 0.90), i.e. noisy links
    # that purification CAN lift above threshold. Tests Proposition 1 without the
    # "a noisy link always fails" premise (only monotonicity is needed).
    if "E10" in todo:
        P = ["shortest", "baseline", "full", "full_hop", "dijkstra", "oracle"]
        cfgs = [grid_cfg(f"E10_g{N}_r{r}", N, P, rounds=r, noisy_lo=0.50, noisy_hi=0.90)
                for N in [4, 5, 6, 7] for r in [2, 3, 4, 5]]
        res = run_block(cfgs, N_MAIN, W, "E10 rescuable noisy links")
        save_trials(res, "E10")
        study["E10"] = summarise(res)
        for c in cfgs:
            study["E10"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])

    # E11 decoupled noise: (a) depolarising strength p with the noisy-link rate
    # fixed at 5%/km; (b) noisy-link rate with p fixed at 5%.
    if "E11" in todo:
        P = ["shortest", "full", "dijkstra", "oracle"]
        PS = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10]
        cfgs = [grid_cfg(f"E11a_g{N}_p{int(round(p * 100)):02d}", N, P, rounds=3, noise=p, noisy_rate=0.05)
                for N in [4, 5, 6] for p in PS]
        cfgs += [grid_cfg(f"E11b_g{N}_q{int(round(q * 100)):02d}", N, P, rounds=3, noise=0.05, noisy_rate=q)
                 for N in [4, 5, 6] for q in PS]
        res = run_block(cfgs, N_SWEEP, W, "E11 decoupled noise")
        save_trials(res, "E11")
        study["E11"] = summarise(res)
        for c in cfgs:
            study["E11"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])

    # E12 held-out heterogeneous topologies: the hop-distance router was designed
    # after inspecting E5, so it is re-evaluated on fresh topologies (seeds 7-12)
    # and freshly sampled source-destination pairs.
    if "E12" in todo:
        P = ["shortest", "baseline", "full", "full_hop", "dijkstra", "dijkstra_w", "oracle"]
        cfgs = []
        rng = np.random.RandomState(8)
        for ts in range(7, 13):
            spec = ("geo", 36, 5.0, 1.4, ts)
            topo = get_topo(spec)
            by_h: Dict[int, list] = {}
            for s in range(topo.n):
                hs = topo.hops_to(s)
                for d in range(s + 1, topo.n):
                    if 2 <= hs[d] <= 6:
                        by_h.setdefault(hs[d], []).append((s, d))
            chosen = []
            for h in sorted(by_h):
                pairs = by_h[h]
                idx = rng.choice(len(pairs), size=min(3, len(pairs)), replace=False)
                chosen += [pairs[i] for i in idx]
            for (s, d) in chosen:
                for r in [2, 3, 4]:
                    cfgs.append({"name": f"E12_t{ts}_{s}-{d}_r{r}", "topo": list(spec), "src": s, "dst": d,
                                 "policies": P, "phys": {"rounds": r}})
        res = run_block(cfgs, N_HET, W, "E12 held-out heterogeneous")
        save_trials(res, "E12")
        study["E12"] = summarise(res)
        for c in cfgs:
            study["E12"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])
        study["E12_topologies"] = {}
        for ts in range(7, 13):
            t = get_topo(("geo", 36, 5.0, 1.4, ts))
            deg = [len(x) for x in t.adj]
            study["E12_topologies"][str(ts)] = {"n": t.n, "m": len(t.edges), "mean_deg": float(np.mean(deg)),
                                                "mean_len_km": float(np.mean(t.elen))}

    # E13 Monte Carlo check of the alternative physics: purification latency
    # (finite raw-pair generation rate) and memory channels.
    if "E13" in todo:
        P = ["shortest", "full", "dijkstra", "oracle"]
        cfgs = []
        for N in [4, 5, 6]:
            for r in [1, 2, 3, 4]:
                for R in [1e4, 1e3, 3e2]:
                    cfgs.append(grid_cfg(f"E13_g{N}_r{r}_R{int(R)}", N, P, rounds=r, gen_rate=R))
                for mem in ["depol2", "deph2"]:
                    cfgs.append(grid_cfg(f"E13_g{N}_r{r}_{mem}", N, P, rounds=r, memory=mem))
        res = run_block(cfgs, N_SWEEP, W, "E13 latency and memory channel")
        save_trials(res, "E13")
        study["E13"] = summarise(res)
        for c in cfgs:
            study["E13"][c["name"]]["slack"] = slack_info(c["topo"], c["phys"], c["src"], c["dst"])

    # resource cost (analytic)
    ph = Physics()
    study["cost"] = {f"r{r}": {"card": purify_cost(ph.clean_F(1.0), r)[0],
                               "diag": purify_cost(ph.clean_F(math.sqrt(2)), r)[0],
                               "F_card": purify_cost(ph.clean_F(1.0), r)[1],
                               "F_diag": purify_cost(ph.clean_F(math.sqrt(2)), r)[1]} for r in range(5)}

    json.dump(study, open(path, "w"), indent=1, default=float)
    print("saved", path)


if __name__ == "__main__":
    main()
