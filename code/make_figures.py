"""make_figures.py -- every figure in the paper, from results_tqe/*.json only."""
import json
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

import stats_util as SU
import design_law as DLM
from qunet_tqe import Physics
from matplotlib.patches import Patch

R = json.load(open("results_tqe/study_tqe.json"))
PV = json.load(open("results_tqe/physics_validation.json"))
DL = json.load(open("results_tqe/design_law.json"))
OUT = "figs"
os.makedirs(OUT, exist_ok=True)

# validated categorical slots (blue, orange, aqua) + neutrals; identity also carried by marker/linestyle
C = {"shortest": "#8a8985", "baseline": "#eb6834", "full": "#2a78d6", "dijkstra": "#1baf7a",
     "oracle": "#0b0b0b", "dijkstra_w": "#1baf7a", "full_hop": "#2a78d6"}
MK = {"shortest": "o", "baseline": "s", "full": "D", "dijkstra": "^", "oracle": "x", "full_hop": "d"}
LS = {"shortest": "-", "baseline": "-", "full": "-", "dijkstra": "-", "oracle": (0, (3, 2))}
NAME = {"shortest": "Shortest path (BFS)", "baseline": r"$F^3/d$", "full": "PG (local greedy)",
        "dijkstra": r"Dijkstra($-\log F$)", "oracle": "Exact oracle", "full_hop": "PG-hop"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
    "axes.edgecolor": INK2, "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
    "axes.labelcolor": INK, "text.color": INK, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.5, "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.4, "lines.markersize": 4.5, "legend.frameon": False,
    "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
W1, W2 = 3.5, 7.16   # IEEE single / double column (in)


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.pdf")
    fig.savefig(f"{OUT}/{name}.png")
    plt.close(fig)


def sr(block, key, pol):
    return 100 * R[block][key]["policies"][pol]["sr"]


def slack_ticks(ax, xs, ss, fmt="{}"):
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{fmt.format(x)}\n{('−1' if s < 0 else str(s))}" for x, s in zip(xs, ss)])


def regime_shade(ax, xs, ss, width=1.0):
    """light background bands: s = -1 (gray), s = 0 (warm gray)."""
    for x, s in zip(xs, ss):
        if s < 0:
            ax.axvspan(x - width / 2, x + width / 2, color="#f0efec", zorder=0, lw=0)
        elif s == 0:
            ax.axvspan(x - width / 2, x + width / 2, color="#fbf1dc", zorder=0, lw=0)


# ---------------------------------------------------------------------------
# Fig. detour slack: clean profile + regime map
def fig_slack():
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.55), gridspec_kw={"width_ratios": [1.0, 1.1]})
    shades = {4: "#9ec5f4", 5: "#5598e7", 6: "#2a78d6", 7: "#1c5cab", 8: "#0d366b"}
    for N in [4, 5, 6, 7, 8]:
        ph = Physics(rounds=3)
        wc, wd = DLM.wcd(ph)
        ks = [0, 1, 2, 3]
        fs = [DLM.fstar(ph, N, k, wc, wd) for k in ks]
        a.plot(ks, fs, marker="o", color=shades[N], ms=3.5)
        a.text(ks[-1] + 0.1, fs[-1], f"{N}×{N}", va="center", fontsize=7, color=INK2)
    a.axhline(0.8, color=INK, lw=0.8, ls=(0, (4, 2)))
    a.text(3.45, 0.803, r"$F_{\rm th}$", va="bottom", ha="right", fontsize=7, color=INK)
    a.set_xticks([0, 1, 2, 3])
    a.set_xlabel(r"extra hops $k$ beyond the minimum $h^*$")
    a.set_ylabel(r"best all-clean fidelity $F^*(k)$")
    a.set_title("(a) Clean-path fidelity budget, $r=3$", loc="left")
    a.set_xlim(-0.2, 3.6)
    # regime map
    Ns, rs = [4, 5, 6, 7, 8], [1, 2, 3, 4, 5]
    cmap = {-1: "#f0efec", 0: "#fbf1dc", 1: "#cde2fb", 2: "#9ec5f4", 3: "#6da7ec", 4: "#3987e5", 5: "#1c5cab"}
    for i, r in enumerate(rs):
        for j, N in enumerate(Ns):
            info = R["E1"][f"E1_g{N}_r{r}"]["slack"]
            sl, m = info["slack"], info["n_viable"]
            b.add_patch(plt.Rectangle((j - 0.47, i - 0.45), 0.94, 0.9, color=cmap[min(sl, 5)], lw=0))
            tcol = "white" if sl >= 4 else INK
            b.text(j, i + 0.15, f"s={sl}" if sl >= 0 else "s=−1", ha="center", va="center", fontsize=7.6,
                   color=tcol, fontweight="bold")
            b.text(j, i - 0.2, f"{m}", ha="center", va="center", fontsize=7.0, color=tcol)
    b.set_xlim(-0.5, 4.5); b.set_ylim(-0.5, 4.5)
    b.set_xticks(range(5)); b.set_xticklabels([f"{N}×{N}" for N in Ns])
    b.set_yticks(range(5)); b.set_yticklabels([f"{r}" for r in rs])
    b.set_ylabel("BBPSSW rounds per link $r$"); b.set_xlabel("grid (corner-to-corner request)")
    b.grid(False); b.spines["left"].set_visible(False); b.spines["bottom"].set_visible(False)
    b.tick_params(length=0)
    b.set_title("(b) Regime map: slack $s$ (bold) and $|\\mathcal{V}|$", loc="left")
    handles = [Patch(color=cmap[-1], label="infeasible ($s=-1$)"), Patch(color=cmap[0], label="routing-irrelevant ($s=0$)"),
               Patch(color=cmap[3], label="routing can matter ($s\\geq1$)")]
    b.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, handlelength=1, columnspacing=0.8)
    fig.tight_layout(w_pad=2.0)
    save(fig, "fig_slack")


# ---------------------------------------------------------------------------
# Fig. purification x routing trend (Table I as a figure)
def fig_purification():
    fig, axs = plt.subplots(1, 5, figsize=(W2, 2.25), sharey=True)
    Ns = [4, 5, 6, 7, 8]
    for ax, r in zip(axs, [1, 2, 3, 4, 5]):
        ss = [R["E1"][f"E1_g{N}_r{r}"]["slack"]["slack"] for N in Ns]
        regime_shade(ax, Ns, ss)
        for p in ["shortest", "baseline", "full", "dijkstra", "oracle"]:
            ys = [sr("E1", f"E1_g{N}_r{r}", p) for N in Ns]
            ax.plot(Ns, ys, color=C[p], marker=MK[p], ls=LS[p], lw=1.2 if p != "oracle" else 1.0,
                    ms=4 if p != "oracle" else 5, mfc="white" if p == "shortest" else C[p], zorder=3)
        ax.set_title(f"$r={r}$", loc="left")
        slack_ticks(ax, Ns, ss)
        ax.set_ylim(-4, 104)
        ax.set_xlabel("$N$  /  $s$")
    axs[0].set_ylabel("success rate (%)")
    axs[0].set_yticks([0, 20, 40, 60, 80, 100])
    handles = [Line2D([], [], color=C[p], marker=MK[p], ls=LS[p], mfc="white" if p == "shortest" else C[p],
                      label=NAME[p]) for p in ["shortest", "baseline", "full", "dijkstra", "oracle"]]
    handles += [Patch(color="#fbf1dc", label="$s=0$"), Patch(color="#f0efec", label="$s=-1$")]
    fig.legend(handles=handles, loc="upper center", ncol=7, bbox_to_anchor=(0.5, 1.08), handlelength=1.8,
               columnspacing=1.0)
    fig.tight_layout(w_pad=0.4)
    save(fig, "fig_purification")


# ---------------------------------------------------------------------------
# Fig. ablation
def fig_ablation():
    modes = ["shortest", "baseline", "beta_only", "alpha_only", "t_only", "alpha_t", "cheb_only", "m_only",
             "alpha_m", "m_t", "full", "full_t", "full_hop", "dijkstra", "oracle"]
    lab = {"shortest": "BFS", "baseline": r"$F^3/d$", "beta_only": r"$\beta{=}0.75$",
           "alpha_only": r"$\beta{=}0.75$ + $\alpha$", "t_only": r"$\beta{=}0.75$ + $T$",
           "alpha_t": r"$\beta{=}0.75$ + $\alpha$ + $T$", "cheb_only": r"$\beta{=}0.75$, Chebyshev $d$",
           "m_only": r"$\beta{=}0.75$ + $M$", "alpha_m": r"$\beta{=}0.75$ + $\alpha$ + $M$",
           "m_t": r"$\beta{=}0.75$ + $M$ + $T$", "full": r"PG", "full_t": r"PG + $T$",
           "full_hop": r"PG-hop", "dijkstra": r"Dijkstra($-\log F$)", "oracle": "oracle"}
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 3.0), gridspec_kw={"width_ratios": [1.25, 1]})
    blk = R["E2"]["E2_g5_r3"]["policies"]
    y = np.arange(len(modes))[::-1]
    for yi, m in zip(y, modes):
        s = blk[m]
        col = C.get(m, "#2a78d6" if m in ("m_only", "alpha_m", "full_t", "m_t", "full_hop") else "#eb6834")
        if m in ("beta_only", "alpha_only", "t_only", "cheb_only", "alpha_t"):
            col = "#eb6834"
        a.errorbar(100 * s["sr"], yi, xerr=[[100 * (s["sr"] - s["sr_lo"])], [100 * (s["sr_hi"] - s["sr"])]],
                   fmt=MK.get(m, "D" if col == "#2a78d6" else "s"), color=col, ms=4.5, capsize=2, lw=1)
        a.text(103.9, yi, f"{100 * s['sr']:.1f}", va="center", ha="right", fontsize=6.8, color=INK2)
    a.set_yticks(y); a.set_yticklabels([lab[m] for m in modes])
    a.axvline(100 * blk["oracle"]["sr"], color=INK, lw=0.7, ls=(0, (3, 2)), zorder=0)
    a.set_xlabel("success rate (%), 95% Wilson CI")
    a.set_title(f"(a) Ablation, 5×5, $r=3$, $n={blk['full']['n']}$", loc="left")
    a.set_xlim(71, 104)
    a.set_xticks([75, 80, 85, 90, 95, 100])
    # headroom captured across the three s>=1 configurations, 95% paired-bootstrap CIs
    cfgs = [("E2_g4_r3", "4×4, $r=3$"), ("E2_g5_r3", "5×5, $r=3$"), ("E2_g6_r4", "6×6, $r=4$")]
    ms = ["baseline", "beta_only", "alpha_only", "m_only", "full", "dijkstra"]
    ml = [r"$F^3/d$", r"$\beta{=}0.75$", r"$\beta{=}0.75$+$\alpha$", r"$\beta{=}0.75$+$M$", "PG", r"Dijkstra($-\log F$)"]
    cols = ["#9ec5f4", "#2a78d6", "#0d366b"]
    x = np.arange(len(ms))
    for i, (k, l) in enumerate(cfgs):
        n = R["E2"][k]["policies"]["full"]["n"]
        est, lo, hi = zip(*[SU.headroom_ci("E2", k, m) for m in ms])
        est, lo, hi = np.array(est), np.array(lo), np.array(hi)
        b.bar(x + (i - 1) * 0.26, est, width=0.24, color=cols[i], label=f"{l} ($n={n}$)", edgecolor="white", lw=0.4)
        b.errorbar(x + (i - 1) * 0.26, est, yerr=[est - lo, hi - est], fmt="none", ecolor=INK2, lw=0.7, capsize=1.2)
    b.axhline(100, color=INK, lw=0.7, ls=(0, (3, 2)))
    b.set_xticks(x); b.set_xticklabels(ml, fontsize=6.8, rotation=25, ha="right", rotation_mode="anchor")
    b.set_ylabel("share of BFS-to-oracle gap closed (%)")
    b.set_ylim(0, 128)
    b.set_yticks([0, 20, 40, 60, 80, 100])
    b.set_title("(b) Gap closed, 95% CI", loc="left")
    b.legend(loc="upper left", ncol=2, fontsize=6.6, columnspacing=0.8, handlelength=1.2)
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig_ablation")


# ---------------------------------------------------------------------------
# Fig. noise sweep
def fig_noise():
    fig, axs = plt.subplots(2, 3, figsize=(W2, 3.9), sharey=True)
    ps = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
    pols = ["shortest", "full", "dijkstra", "oracle"]
    for row, (tag, var, lab) in enumerate([("E11a", "p", "depolarizing strength $p$ (%)"),
                                          ("E11b", "q", "noisy-link rate $q$ (%/km)")]):
        for ax, N in zip(axs[row], [4, 5, 6]):
            keys = [f"{tag}_g{N}_{var}{x:02d}" for x in ps]
            ss = [R["E11"][k]["slack"]["slack"] for k in keys]
            regime_shade(ax, ps, ss)
            for pol in pols:
                ys = [100 * R["E11"][k]["policies"][pol]["sr"] for k in keys]
                ax.plot(ps, ys, color=C[pol], marker=MK[pol], ls=LS[pol], ms=3.4,
                        mfc="white" if pol == "shortest" else C[pol], lw=1.1, zorder=3)
            fixed = "$q=5$%/km" if var == "p" else "$p=5$%"
            ax.set_title(f"{N}×{N}, $r=3$, {fixed}", loc="left")
            slack_ticks(ax, ps, ss)
            ax.set_xlabel(lab + "  /  $s$")
            ax.set_ylim(-4, 104)
        axs[row][0].set_ylabel("success rate (%)")
    handles = [Line2D([], [], color=C[p], marker=MK[p], ls=LS[p], mfc="white" if p == "shortest" else C[p],
                      label=NAME[p]) for p in pols]
    handles += [Patch(color="#fbf1dc", label="$s=0$"), Patch(color="#f0efec", label="$s=-1$")]
    fig.legend(handles=handles, loc="upper center", ncol=6, bbox_to_anchor=(0.5, 1.04), handlelength=1.8,
               columnspacing=1.0)
    fig.tight_layout(w_pad=0.6, h_pad=1.0)
    save(fig, "fig_noise")


# ---------------------------------------------------------------------------
# Fig. coherence-time design curve
def fig_coherence():
    T2S = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.5), gridspec_kw={"width_ratios": [1, 1.1]})
    # (a) minimum T2 for >= 90% success with the best route, per grid; BFS never reaches 90% at p = 5%
    shades = {4: "#9ec5f4", 5: "#5598e7", 6: "#2a78d6", 7: "#0d366b"}
    mks = {4: "o", 5: "s", 6: "^", 7: "D"}
    for N in [4, 5, 6, 7]:
        xs, ys = [], []
        for r in [1, 2, 3, 4]:
            mins = [T for T in T2S if R["E4"][f"E4_g{N}_r{r}_T{T:g}"]["policies"]["oracle"]["sr"] >= 0.90]
            if mins:
                xs.append(r); ys.append(min(mins))
        a.plot(xs, ys, color=shades[N], marker=mks[N], ms=4.5, label=f"{N}×{N}")
    bfs_max = max(R["E4"][k]["policies"]["shortest"]["sr"] for k in R["E4"])
    a.set_yscale("log")
    tv = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5]
    a.yaxis.set_major_locator(FixedLocator(tv)); a.yaxis.set_major_formatter(FixedFormatter([f"{t:g}" for t in tv]))
    a.yaxis.set_minor_locator(NullLocator())
    a.set_ylim(0.008, 7)
    a.set_xticks([1, 2, 3, 4]); a.set_xlim(0.7, 4.3)
    a.set_xlabel("BBPSSW rounds per link $r$")
    a.set_ylabel(r"minimum $T_2$ for $\geq$90% success (s)")
    a.set_title(r"(a) Memory needed with the best route", loc="left")
    a.legend(loc="upper right", ncol=2, fontsize=7, columnspacing=0.8)
    a.text(0.03, 0.04, f"shortest path never reaches 90%\n(max {100 * bfs_max:.1f}% over all cells)",
           transform=a.transAxes, fontsize=6.8, color=INK2, va="bottom")
    # (b) routing headroom map for 5x5: oracle - BFS
    M = np.zeros((4, len(T2S)))
    S = np.zeros((4, len(T2S)), int)
    for i, r in enumerate([1, 2, 3, 4]):
        for j, T in enumerate(T2S):
            blk = R["E4"][f"E4_g5_r{r}_T{T:g}"]
            M[i, j] = 100 * (blk["policies"]["oracle"]["sr"] - blk["policies"]["shortest"]["sr"])
            S[i, j] = blk["slack"]["slack"]
    im = b.imshow(M, origin="lower", aspect="auto", cmap=matplotlib.colors.LinearSegmentedColormap.from_list(
        "seqblue", ["#fcfcfb", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]), vmin=0, vmax=max(30, M.max()))
    for i in range(4):
        for j in range(len(T2S)):
            s = S[i, j]
            tc = "white" if M[i, j] > 18 else INK
            b.text(j, i + 0.18, (f"s={s}" if s >= 0 else "s=−1"), ha="center", va="center", fontsize=7.0, color=tc)
            b.text(j, i - 0.2, f"{M[i, j]:.0f}", ha="center", va="center", fontsize=7.0, color=tc)
    b.set_xticks(range(len(T2S))); b.set_xticklabels([f"{T:g}" for T in T2S])
    b.set_yticks(range(4)); b.set_yticklabels(["1", "2", "3", "4"])
    b.set_xlabel(r"memory coherence time $T_2$ (s)"); b.set_ylabel("rounds $r$")
    b.grid(False)
    b.set_title(r"(b) 5×5: slack $s$ and routing headroom (pp)", loc="left")
    cb = fig.colorbar(im, ax=b, fraction=0.05, pad=0.02)
    cb.set_label("pp", fontsize=7); cb.ax.tick_params(labelsize=6.5); cb.outline.set_linewidth(0.4)
    fig.tight_layout(w_pad=1.2)
    save(fig, "fig_coherence")


# ---------------------------------------------------------------------------
# Fig. heterogeneous topologies
def fig_hetero():
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.7), gridspec_kw={"width_ratios": [0.72, 1, 1]})
    a = axs[0]
    topo = R["E5_topologies"]["1"]
    xy = np.array(topo["coords"])
    for (u, v) in topo["edges"]:
        a.plot([xy[u, 0], xy[v, 0]], [xy[u, 1], xy[v, 1]], color="#c3c2b7", lw=0.6, zorder=1)
    a.scatter(xy[:, 0], xy[:, 1], s=9, color="#2a78d6", zorder=2, edgecolor="white", lw=0.4)
    a.set_aspect("equal"); a.set_xlabel("km"); a.set_ylabel("km")
    a.set_title(f"(a) Example ({topo['n']} nodes)", loc="left")
    a.grid(False)
    series = [("oracle", -0.26, "x", INK), ("full_hop", 0.0, "d", "#0d366b"), ("full", 0.26, "o", "#86b6ef")]
    for ax, blk, title in [(axs[1], "E5", "(b) Development topologies 1–6"), (axs[2], "E12", "(c) Held-out topologies 7–12")]:
        groups = {"0": [], "1": [], "2+": []}
        for k, v in R[blk].items():
            m = v["slack"]["n_viable"]
            groups["0" if m == 0 else ("1" if m == 1 else "2+")].append(v["policies"])
        rng = np.random.RandomState(0)
        for gi, (g, Ps) in enumerate(groups.items()):
            if not Ps:
                continue
            for pol, off, mk, colr in series:
                vals = np.array([100 * (P[pol]["sr"] - P["shortest"]["sr"]) for P in Ps])
                jit = rng.uniform(-0.07, 0.07, len(vals))
                kw = dict(s=8, marker=mk, zorder=3, alpha=0.9)
                if mk == "d":
                    kw.update(facecolor="white", edgecolor=colr, lw=0.8)
                elif mk == "o":
                    kw.update(color=colr, edgecolor=INK2, lw=0.3)
                else:
                    kw.update(color=colr, lw=0.7)
                ax.scatter(gi + off + jit, vals, **kw)
        ax.axhline(0, color=INK2, lw=0.6)
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels([f"$|\\mathcal{{V}}|=0$\n({len(groups['0'])})", f"$|\\mathcal{{V}}|=1$\n({len(groups['1'])})",
                            f"$|\\mathcal{{V}}|\\geq2$\n({len(groups['2+'])})"])
        ax.set_title(title, loc="left")
        ax.set_ylim(-95, 55)
    axs[1].set_ylabel("gain over shortest path (pp)")
    h = [Line2D([], [], color=INK, marker="x", ls="", label=r"oracle"),
         Line2D([], [], color="#0d366b", marker="d", mfc="white", ls="", label="PG-hop"),
         Line2D([], [], color="#86b6ef", marker="o", mec=INK2, mew=0.3, ls="", label="PG")]
    axs[2].legend(handles=h, loc="lower left", fontsize=6.8)
    fig.tight_layout(w_pad=0.8)
    save(fig, "fig_hetero")


# ---------------------------------------------------------------------------
# Fig. physics validation
def fig_physics():
    fig, (a, b) = plt.subplots(2, 1, figsize=(W1, 3.0))
    rows = PV["bbpssw"]
    Fin = np.linspace(0.5, 1.0, 200)
    e = (1 - Fin) / 3
    tb = (Fin ** 2 + e ** 2) / (Fin ** 2 + 2 * Fin * e + 5 * e ** 2)
    a.plot(Fin, Fin, color="#c3c2b7", lw=0.8, ls=(0, (2, 2)), label="$F'=F$")
    a.plot(Fin, tb, color="#2a78d6", lw=1.3, label="recurrence (2)")
    a.scatter([r["F_in"] for r in rows], [r["F_dm"] for r in rows], s=10, facecolor="white",
              edgecolor=INK, lw=0.7, zorder=4, label="density matrix")
    a.set_xlabel("input $F$", fontsize=7); a.set_ylabel("output $F'$", fontsize=7)
    a.set_title("(a) one round", loc="left", fontsize=7.5)
    a.legend(loc="lower right", fontsize=6.3, handlelength=1.4)
    a.set_xlim(0.5, 1.0); a.set_ylim(0.5, 1.0)
    a.tick_params(labelsize=6.5)
    cols = ["#0d366b", "#2a78d6", "#6da7ec", "#eb6834", "#c35c25"]
    mk = ["o", "s", "^", "D", "v"]
    for row, col, m in zip(PV["gate_noise"], cols, mk):
        f = row["F_rounds"]
        b.plot(range(len(f)), f, marker=m, color=col, ms=2.8, lw=1.0, label=f"$\\epsilon={100 * row['eps']:g}\\%$")
    b.set_xlabel("rounds $r$", fontsize=7); b.set_ylabel("purified $F$", fontsize=7)
    b.set_xticks(range(5))
    b.set_title("(b) gate error $\\epsilon$", loc="left", fontsize=7.5)
    b.legend(loc="upper center", bbox_to_anchor=(0.5, 1.02), fontsize=6.0, ncol=5, handlelength=1.0,
             columnspacing=0.6, handletextpad=0.3)
    b.set_ylim(0.91, 1.002)
    b.tick_params(labelsize=6.5)
    fig.tight_layout(h_pad=0.6)
    save(fig, "fig_physics")


# ---------------------------------------------------------------------------
# Fig. design law: purification latency and memory channel
def fig_design_law():
    from matplotlib.lines import Line2D
    rates = DL["rates"]
    xs = [r if r != "inf" else 1e6 for r in rates]
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.75))
    shades = {4: "#9ec5f4", 5: "#5598e7", 6: "#2a78d6", 7: "#1c5cab", 8: "#0d366b"}
    mks = {4: "o", 5: "s", 6: "^", 7: "D", 8: "v"}
    PLA = DL["latency_all_links"]
    pr = [1e4, 3e3, 1e3, 3e2, 1e2]

    def curve(ax, mem, N, col, mk, label, annotate, off=(0, 4)):
        ys, rs = [], []
        for R_ in rates:
            rk = "inf" if R_ == "inf" else str(int(R_))
            e = DL["min_T2"][f"{mem}|{rk}|{N}|1"]
            ys.append(e["best_T2"] if e["best_T2"] is not None else np.nan)
            rs.append(e["best_r"])
        ax.plot(xs, ys, color=col, marker=mk, ms=3.6, lw=1.2, label=label)
        if annotate:
            for x, y, r in zip(xs, ys, rs):
                if r is not None and np.isfinite(y):
                    ax.annotate(f"{r}", (x, y), textcoords="offset points", xytext=off, ha="center",
                                va="center", fontsize=7, color=INK2)

    def pess(ax, mem, N, col, mk, marks=True):
        ax.plot(pr, [PLA[f"{mem}|{int(x)}|{N}"]["best_T2"] for x in pr], color=col, ls=(0, (4, 2)), lw=0.9,
                marker=mk if marks else None, mfc="white", ms=2.8)

    for N in [4, 5, 6, 7, 8]:
        curve(a, "half", N, shades[N], mks[N], f"{N}×{N}", N in (4, 8), off=(0, -8) if N == 4 else (0, 8))
        pess(a, "half", N, shades[N], mks[N], marks=False)
    chans = [("half", "#2a78d6", "s", "baseline map (5)", (0, -8)),
             ("deph2", "#eb6834", "^", "per-qubit dephasing", (8, 0)),
             ("depol2", "#1baf7a", "D", "per-qubit depolarizing", (0, 8))]
    for mem, col, mk, lab, off in chans:
        curve(b, mem, 5, col, mk, lab, mem == "half", off=off)
        pess(b, mem, 5, col, mk)
    # discrete-event thresholds (Mode R, mean rule, 95% interval), best of the simulated round counts
    import os
    dpath = os.path.join("des_validation", "results_des", "design_points.json")
    if os.path.exists(dpath):
        DP = json.load(open(dpath))
        for mem, col, mk, lab, off in chans:
            for R_ in (100.0, 1000.0):
                pts = [v for v in DP.values() if v["memory"] == mem and v["R"] == R_ and v["target"] == 1
                       and v["kappa"] > 0 and v["des_T2"]]
                if not pts:
                    continue
                v = min(pts, key=lambda p: p["des_T2"])
                b.errorbar([R_ * 0.78], [v["des_T2"]], yerr=[[v["des_T2"] - v["des_lo"]], [v["des_hi"] - v["des_T2"]]],
                           fmt=mk, mfc="white", mec=col, ecolor=col, ms=5.5, mew=1.3, lw=1.0, zorder=5)
    ha, la = b.get_legend_handles_labels()
    ha += [Line2D([], [], color=INK2, ls=(0, (4, 2)), lw=1.0),
           Line2D([], [], color=INK2, marker="o", mfc="white", ls="none", ms=5)]
    la += ["dashed: all links wait (pessimistic)", "open: discrete-event simulation"]
    tv = [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50]
    for ax in (a, b):
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.xaxis.set_major_locator(FixedLocator([1e2, 1e3, 1e4, 1e5, 1e6]))
        ax.xaxis.set_major_formatter(FixedFormatter(["100 Hz", "1 kHz", "10 kHz", "100 kHz", "∞"]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_locator(FixedLocator(tv)); ax.yaxis.set_major_formatter(FixedFormatter([f"{t:g}" for t in tv]))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_xlabel("raw-pair generation rate per link $R$")
        ax.set_ylim(0.015, 60)
        ax.set_xlim(60, 1.6e6)
    a.set_ylabel(r"min. $T_2$ for $s\geq1$ (s)")
    a.set_title("(a) Baseline memory map, by grid size", loc="left")
    b.set_title("(b) 5×5 grid, by memory channel", loc="left")
    ha_a, la_a = a.get_legend_handles_labels()
    ha_a.append(Line2D([], [], color=INK2, ls=(0, (4, 2)), lw=0.9)); la_a.append("all links wait")
    a.legend(ha_a, la_a, loc="upper right", ncol=2, fontsize=6.4, columnspacing=0.8)
    b.legend(ha, la, loc="upper right", fontsize=6.0)
    a.text(0.02, 0.03, "digits: optimal rounds $r^*$", transform=a.transAxes, fontsize=6.3, color=INK2)
    b.text(0.02, 0.03, "digits: $r^*$, baseline map", transform=b.transAxes, fontsize=6.3, color=INK2)
    fig.tight_layout(w_pad=1.5)
    save(fig, "fig_design_law")


if __name__ == "__main__":
    for f in [fig_slack, fig_purification, fig_ablation, fig_noise, fig_coherence, fig_hetero, fig_physics,
              fig_design_law]:
        try:
            f()
            print("ok", f.__name__)
        except Exception as ex:
            import traceback
            traceback.print_exc()
            print("FAIL", f.__name__, ex)
