"""continuous_links.py -- routing with continuously distributed link quality (block E15).

Every link's depolarizing strength is drawn independently from a gamma distribution with the
default mean p = 5% and coefficient of variation c in {0.5, 1, 2}; there are no separately
"noisy" links. Corner-to-corner requests on 4x4..7x7 grids, r = 2..5 BBPSSW rounds, baseline
memory map at T2 = 0.1 s, R = inf, n = 5000 paired trials per configuration (common random
numbers, seeds as in the main study). The nominal slack s is the closed-form slack of the
bimodal model's clean links, i.e. at the mean depolarizing strength.

Run from the repository root. Writes results_tqe/continuous_links.json,
results_tqe/trials/E15.npz, paper/tab_continuous.tex and paper/numbers_cont.tex.
"""
from __future__ import annotations

import json

import numpy as np
from scipy import stats as sst

import design_law as DL
import qunet_tqe as q

POLS = ["shortest", "baseline", "full", "full_hop", "dijkstra", "oracle"]
NAMES = {"shortest": "BFS", "baseline": "$F^3/d$", "full": "PG", "full_hop": "PG-hop",
         "dijkstra": "Dijkstra", "oracle": "Oracle"}
GRIDS, ROUNDS, CVS, N_TR, SEED0 = (4, 5, 6, 7), (2, 3, 4, 5), (0.5, 1.0, 2.0), 5000, 20260922


def mcnemar(a, b):
    w, l = int(np.sum(a & ~b)), int(np.sum(~a & b))
    return w, l, (1.0 if w + l == 0 else float(min(1.0, 2 * sst.binom.cdf(min(w, l), w + l, 0.5))))


def gap_ci(a, r, t, B=2000, seed=7):
    gap = t.mean() - r.mean()
    if gap < 0.005:
        return None
    est = (a.mean() - r.mean()) / gap
    rng = np.random.default_rng(seed)
    n, v = len(a), []
    for _ in range(B):
        i = rng.integers(0, n, n)
        g = t[i].mean() - r[i].mean()
        if g > 0:
            v.append((a[i].mean() - r[i].mean()) / g)
    return 100 * est, 100 * np.percentile(v, 2.5), 100 * np.percentile(v, 97.5)


def main():
    out, arrays = {}, {}
    for cv in CVS:
        for N in GRIDS:
            for r in ROUNDS:
                key = f"E15_c{cv:g}_g{N}_r{r}"
                topo = q.Topology.grid(N)
                ph = q.Physics(rounds=r, link_model="continuous", p_cv=cv)
                S = np.zeros((N_TR, len(POLS)), bool)
                for i in range(N_TR):
                    o = q.run_trial(topo, ph, 0, N * N - 1, SEED0 + i, POLS)
                    S[i] = [bool(o[p][1]) for p in POLS]
                arrays[key + "__succ"] = S
                arrays[key + "__policies"] = np.array(POLS)
                c = {p: S[:, j] for j, p in enumerate(POLS)}
                s_nom = DL.slack(q.Physics(rounds=r), N)
                row = {"cv": cv, "N": N, "r": r, "s_nominal": s_nom, "n": N_TR,
                       "sr": {p: float(c[p].mean()) for p in POLS}}
                row["headroom_pp"] = 100 * (row["sr"]["oracle"] - row["sr"]["shortest"])
                row["pg_gap"] = gap_ci(c["full"].astype(float), c["shortest"].astype(float), c["oracle"].astype(float))
                row["pghop_gap"] = gap_ci(c["full_hop"].astype(float), c["shortest"].astype(float), c["oracle"].astype(float))
                row["pg_vs_bfs"] = mcnemar(c["full"], c["shortest"])
                row["dij_vs_or_disc"] = int(np.sum(c["dijkstra"] != c["oracle"]))
                row["oracle_beats_bfs_trials"] = int(np.sum(c["oracle"] & ~c["shortest"]))
                out[key] = row
                print(key, f"s={s_nom:+d}", {NAMES[p]: round(100 * v, 2) for p, v in row["sr"].items()},
                      "gap", None if row["pg_gap"] is None else [round(x, 1) for x in row["pg_gap"]],
                      "dij!=or", row["dij_vs_or_disc"])
    json.dump(out, open("results_tqe/continuous_links.json", "w"), indent=1)
    np.savez_compressed("results_tqe/trials/E15.npz", **arrays)
    tables_and_macros(out)


def tables_and_macros(out):
    rows = list(out.values())
    sens = [x for x in rows if x["headroom_pp"] >= 1.0]
    gaps = [x["pg_gap"][0] for x in sens if x["pg_gap"]]
    hgaps = [x["pghop_gap"][0] for x in sens if x["pghop_gap"]]
    M = {
        "contNcfg": len(rows),
        "contNtrials": f"{sum(x['n'] for x in rows):,}".replace(",", "{,}"),
        "contGapMin": f"{min(gaps):.0f}", "contGapMax": f"{max(gaps):.0f}",
        "contHopGapMin": f"{min(hgaps):.0f}", "contHopGapMax": f"{max(hgaps):.0f}",
        "contDijDiscMax": max(x["dij_vs_or_disc"] for x in rows),
        "contDijDiscCfg": sum(1 for x in rows if x["dij_vs_or_disc"] > 0),
        "contPgLossCfg": sum(1 for x in rows if x["pg_vs_bfs"][1] > x["pg_vs_bfs"][0]),
        "contPgLossMax": max(x["pg_vs_bfs"][1] for x in rows),
    }
    # routing headroom where the nominal slack says routing cannot matter (s <= 0)
    lo = [x for x in rows if x["s_nominal"] <= 0]
    hi = [x for x in rows if x["s_nominal"] >= 1]
    M["contHeadNomZeroMax"] = f"{max(x['headroom_pp'] for x in lo):.1f}"
    M["contHeadNomZeroCfg"] = sum(1 for x in lo if x["headroom_pp"] >= 1.0)
    M["contNomZeroN"] = len(lo)
    hi = [x for x in rows if x["s_nominal"] >= 1]
    M["contHeadNomOneMax"] = f"{max(x['headroom_pp'] for x in hi):.1f}"
    for cv, nm in ((0.5, "Narrow"), (1.0, "Mid"), (2.0, "Wide")):
        g = [x["pg_gap"][0] for x in sens if x["cv"] == cv and x["pg_gap"]]
        h = [x["pghop_gap"][0] for x in sens if x["cv"] == cv and x["pghop_gap"]]
        M[f"contGap{nm}Lo"], M[f"contGap{nm}Hi"] = f"{min(g):.0f}", f"{max(g):.0f}"
        M[f"contHopGap{nm}Lo"], M[f"contHopGap{nm}Hi"] = f"{min(h):.0f}", f"{max(h):.0f}"
        M[f"contSens{nm}N"] = len(g)
    M["contDijGapMax"] = f"{max(100 * (x['sr']['oracle'] - x['sr']['dijkstra']) for x in rows):.1f}"
    w = out["E15_c0.5_g7_r4"]
    M["contWorstBfs"], M["contWorstPg"] = f"{100 * w['sr']['shortest']:.1f}", f"{100 * w['sr']['full']:.1f}"
    e = max(lo, key=lambda x: x["headroom_pp"])
    M["contExBfs"], M["contExOr"] = f"{100 * e['sr']['shortest']:.1f}", f"{100 * e['sr']['oracle']:.1f}"
    M["contExN"], M["contExR"], M["contExC"] = e["N"], e["r"], f"{e['cv']:g}"
    M["contOneLowCfg"] = sum(1 for x in hi if x["headroom_pp"] < 1.0)
    M["contOneN"] = len(hi)
    M["contTieCfg"] = sum(1 for x in rows if 100 * max(x["sr"].values()) - 100 * min(x["sr"].values()) == 0)
    with open("paper/numbers_cont.tex", "w") as f:
        f.write("% generated by continuous_links.py -- do not edit\n")
        for k, v in M.items():
            f.write("\\newcommand{\\%s}{%s}\n" % (k, v))

    def fs(s):
        return f"${s}$" if s < 0 else str(s)
    L = [r"\begin{table*}[!t]", r"\centering",
         r"\caption{Continuous link quality (E15): every link's depolarizing strength $p_e$ is gamma-distributed with mean 5\% and "
         r"coefficient of variation $c_v$ (capped at 1); corner-to-corner requests, baseline map, $T_2=0.1$\,s, $R=\infty$, $n=" + str(N_TR) +
         r"$ paired trials per row. $s_{\rm nom}$: closed-form slack at the mean strength. Success rates in \%; gap closed by PG "
         r"with 95\% paired-bootstrap interval; ``---'': headroom below 1\,pp.}",
         r"\label{tab:continuous}", r"\scriptsize", r"\setlength{\tabcolsep}{3pt}",
         r"\begin{tabular}{@{}cccrrrrrrrcc@{}}", r"\toprule",
         r"$c_v$ & Grid & $r$ & $s_{\rm nom}$ & BFS & $F^3/d$ & PG & PG-hop & Dijkstra & Oracle & Headroom (pp) & PG gap closed (\%) \\",
         r"\midrule"]
    last = None
    for x in sorted(rows, key=lambda x: (x["cv"], x["N"], x["r"])):
        if last is not None and x["cv"] != last:
            L.append(r"\midrule")
        last = x["cv"]
        g = x["pg_gap"] if x["headroom_pp"] >= 1.0 else None
        gs = "---" if g is None else "$%.0f$ [$%.0f$, $%.0f$]" % tuple(g)
        L.append(f"{x['cv']:g} & {x['N']}$\\times${x['N']} & {x['r']} & {fs(x['s_nominal'])} & " +
                 " & ".join(f"{100 * x['sr'][p]:.1f}" for p in POLS) + f" & {x['headroom_pp']:.1f} & {gs} \\\\")
    L += [r"\bottomrule", r"\end{tabular}", r"\end{table*}"]
    open("paper/tab_continuous.tex", "w").write("% generated by continuous_links.py -- do not edit\n" + "\n".join(L) + "\n")
    print(M)


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "--tables":
        tables_and_macros(json.load(open("results_tqe/continuous_links.json")))
    else:
        main()
