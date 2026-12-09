"""make_tables.py -- LaTeX tables and number macros for the paper, from results_tqe only.
Writes paper/numbers.tex (\\newcommand macros used in the text) and paper/tab_*.tex."""
import json
import math
import os

import numpy as np

import stats_util as SU
import design_law as DLM
from qunet_tqe import Physics, Topology, detour_slack, purify
from stats_util import holm

R = json.load(open("results_tqe/study_tqe.json"))
PV = json.load(open("results_tqe/physics_validation.json"))
DL = json.load(open("results_tqe/design_law.json"))
CX = json.load(open("results_tqe/counterexample.json"))
os.makedirs("paper", exist_ok=True)
M = {}   # macro name -> string


def mac(name, val):
    assert name.isalpha(), name
    M[name] = str(val)


def pc(x, d=1):
    return f"{100 * x:.{d}f}"


def P(block, key):
    return R[block][key]["policies"]


def pair(block, key, name):
    return R[block][key]["paired"][name]


def sfmt(s):
    return "$-1$" if s < 0 else f"${s}$"


def sci(x):
    if x == 0:
        return r"10^{-16}"
    m, e = f"{x:.0e}".split("e")
    return rf"{m}\times10^{{{int(e)}}}"


def paired_np(block, key, a, b):
    """(a wins, b wins, exact McNemar p) from raw trials."""
    from scipy import stats as sst
    S, pols = SU.succ(block, key)
    x, y = S[:, pols.index(a)], S[:, pols.index(b)]
    w, l = int(np.sum(x & ~y)), int(np.sum(~x & y))
    p = 1.0 if w + l == 0 else float(min(1.0, 2 * sst.binom.cdf(min(w, l), w + l, 0.5)))
    return w, l, p


def pfmt(p):
    if p >= 0.9995:
        return "1"
    if p >= 1e-3:
        return f"{p:.3f}"
    return r"$<10^{-3}$"


GRID_BLOCKS = ["E1", "E3", "E4", "E8", "E10", "E11", "E13"]
BIMODAL_GRID = ["E1", "E3", "E4", "E8", "E11", "E13"]

# ---------------------------------------------------------------- sizes
meta = R["meta"]["n"]
mac("nMain", meta["main"])
mac("nAbl", meta["ablation"])
mac("nOne", R["E1"]["E1_g5_r3"]["policies"]["full"]["n"])
blocks_all = [b for b in R if b.startswith("E") and "_" not in b]
mac("nConfigs", sum(len(R[b]) for b in blocks_all))
ntot = sum(next(iter(v["policies"].values()))["n"] for b in blocks_all for v in R[b].values())
mac("nTotalTrials", f"{ntot:,}".replace(",", "{,}"))

# ---------------------------------------------------------------- headline (5x5, r=3)
k5 = "E1_g5_r3"
h = P("E1", k5)
mac("bfsFive", pc(h["shortest"]["sr"], 2))
mac("fdFive", pc(h["baseline"]["sr"], 2))
mac("adpFive", pc(h["full"]["sr"], 2))
mac("hopFive", pc(h["full_hop"]["sr"], 2))
mac("dijFive", pc(h["dijkstra"]["sr"], 2))
mac("orFive", pc(h["oracle"]["sr"], 2))
c = pair("E1", k5, "full__vs__shortest")
mac("gainFive", f"{c['diff_pp']:.2f}")
mac("gainFiveLo", f"{c['ci_lo_pp']:.2f}")
mac("gainFiveHi", f"{c['ci_hi_pp']:.2f}")
mac("headFive", f"{100 * (h['oracle']['sr'] - h['shortest']['sr']):.2f}")
est, lo, hi = SU.headroom_ci("E1", k5, "full")
mac("capFive", f"{est:.1f}"); mac("capFiveLo", f"{lo:.1f}"); mac("capFiveHi", f"{hi:.1f}")
mac("capFdFive", f"{SU.headroom_ci('E1', k5, 'baseline')[0]:.1f}")
mac("locFive", f"{100 * (h['oracle']['sr'] - h['full']['sr']):.2f}")
# paired Wald interval for the price of locality (oracle - PG), as for the other paired differences
_S, _pols = SU.succ("E1", k5)
_x, _y = _S[:, _pols.index("oracle")], _S[:, _pols.index("full")]
_n = len(_x); _d = (_x.astype(int) - _y.astype(int))
_se = np.sqrt(np.var(_d, ddof=0) / _n)
mac("locFiveLo", f"{100 * (_d.mean() - 1.96 * _se):.2f}"); mac("locFiveHi", f"{100 * (_d.mean() + 1.96 * _se):.2f}")
# PG-hop versus PG on the routing-sensitive rows of Table III
_dd = []
for _k, _v in R["E1"].items():
    if _v["slack"]["slack"] >= 1:
        _dd.append(100 * (_v["policies"]["full_hop"]["sr"] - _v["policies"]["full"]["sr"]))
mac("hopWorseMax", f"{-min(_dd):.1f}"); mac("hopBetterMax", f"{max(_dd):.1f}")

# ---------------------------------------------------------------- regime checks over grid blocks
n_cfg = n_route = n_pos = 0
disc = 0
for blk in GRID_BLOCKS:
    for k, v in R[blk].items():
        n_cfg += 1
        m = v["slack"]["n_viable"]
        c = v["paired"]["oracle__vs__shortest"]
        if m <= 1:
            disc += c["a_only"]
        if v["slack"]["slack"] >= 1:
            n_route += 1
            n_pos += (v["policies"]["oracle"]["sr"] > v["policies"]["shortest"]["sr"])
assert n_pos == n_route, (n_pos, n_route)
mac("nGridCfg", n_cfg)
mac("discIrrel", disc)
mac("nRouteCfgAll", n_route)

# Dijkstra vs oracle in the bimodal model (all blocks with both)
tot_cfg = tot_trials = dd = 0
seen = set()
inform = 0
for blk in ["E1", "E2", "E3", "E5", "E11", "E12", "E13"]:
    Z = SU.trials(blk)
    for k, v in R[blk].items():
        cc = v["paired"].get("oracle__vs__dijkstra")
        if not cc:
            continue
        tot_cfg += 1
        tot_trials += v["policies"]["oracle"]["n"]
        dd += cc["a_only"] + cc["b_only"]
        S, pols = SU.succ(blk, k)
        o, b = S[:, pols.index("oracle")], S[:, pols.index("shortest")]
        n_ = min(len(o), 2000)            # E1/E2 use n = 5000 whose first 2000 trials repeat other blocks
        sig = (o[:n_].tobytes(), b[:n_].tobytes())
        if v["slack"]["n_viable"] < 2 or sig in seen:
            continue
        seen.add(sig)
        inform += int(np.sum(o & ~b))
mac("nDijCfg", tot_cfg)
mac("nDijTrials", f"{tot_trials:,}".replace(",", "{,}"))
mac("dijDisc", dd)
mac("nDijInform", f"{inform:,}".replace(",", "{,}"))

# counterexample
ce = CX["T2_0.02"]
mac("cexTtwo", f"{1000 * ce['T2']:g}")
mac("cexLong", f"{ce['L_long']:.2f}")
mac("cexShort", f"{ce['L_short']:.1f}")
mac("cexFA", f"{ce['FA']:.3f}")
mac("cexFB", f"{ce['FB']:.3f}")

# local router never loses to BFS (bimodal grid blocks) ; caps over E1 s>=1
loss = 0
for blk in BIMODAL_GRID:
    for v in R[blk].values():
        c = v["paired"].get("full__vs__shortest")
        if c:
            loss += c["b_only"]
        else:
            S, pols = None, None
mac("adpLossGrid", loss)
caps, caplo, nsens = [], [], 0
for blk in BIMODAL_GRID + ["E2"]:
    for k, v in R[blk].items():
        if "full" in v["policies"] and v["slack"]["slack"] >= 1:
            hc = SU.headroom_ci(blk, k, "full")
            if hc is None:
                continue
            nsens += 1
            caps.append(hc[0]); caplo.append(hc[1])
mac("nCapCfg", nsens)
mac("capMin", f"{min(caps):.0f}")
mac("capMax", f"{max(caps):.0f}")
mac("capLoMin", f"{min(caplo):.1f}")
capsE1 = [SU.headroom_ci("E1", k, "full")[0] for k, v in R["E1"].items() if v["slack"]["slack"] >= 1]
mac("capOneMin", f"{min(capsE1):.0f}")
caps10 = [SU.headroom_ci("E10", k, "full")[0] for k, v in R["E10"].items() if v["slack"]["slack"] >= 1]
mac("capTenMin", f"{min(caps10):.0f}"); mac("capTenMax", f"{max(caps10):.0f}")
mac("hfMax", f"{max(100 * v['policies']['highest_fidelity']['sr'] for v in R['E1'].values()):.1f}")
mac("maxHalfWidth", f"{max(100 * max(s['sr'] - s['sr_lo'], s['sr_hi'] - s['sr']) for v in R['E1'].values() for s in v['policies'].values()):.1f}")
k7 = "E1_g7_r5"
mac("VSevenFive", R["E1"][k7]["slack"]["n_viable"])
mac("headSevenFive", f"{100 * (P('E1', k7)['oracle']['sr'] - P('E1', k7)['shortest']['sr']):.1f}")

# swap factor bound: longest path any policy took in grid/hetero blocks with success
hmax = 0
for blk in ["E1", "E5", "E12", "E10"]:
    Z = SU.trials(blk)
    for k in R[blk]:
        H = Z[k + "__hops"]
        S = Z[k + "__succ"]
        if S.any():
            hmax = max(hmax, int(H[S].max()))
mac("swapFactorMin", f"{(1 - 0.005) ** (hmax - 1):.3f}")

# ---------------------------------------------------------------- slack / closed form
ph = Physics()
wc, wd = DLM.wcd(ph)
mac("wRatio", f"{wc * wc / wd:.3f}"); mac("wRatioLam", f"{ph.lam_swap * wc * wc / wd:.3f}")
mac("cfChecks", DL["closed_form_check"]["cases"])
mg = DL["margins"]
mac("FzeroFive", f"{mg['g5_r3']['Fstar'][0]:.4f}")
mac("FoneFive", f"{mg['g5_r3']['Fstar'][1]:.4f}")
mac("FzeroSix", f"{mg['g6_r3']['Fstar'][0]:.4f}")
mac("VFive", R["E1"][k5]["slack"]["n_viable"])
mac("marginFive", f"{mg['g5_r3']['margin_last_pass']:.4f}")


def margin(N, r):
    e = mg[f"g{N}_r{r}"]
    vals = [e["margin_first_fail"]]
    if e["margin_last_pass"] is not None:
        vals.append(e["margin_last_pass"])
    return min(vals)


# ---------------------------------------------------------------- Table: purification x routing
rows = []
E1 = R["E1"]
for N in [4, 5, 6, 7, 8]:
    for r in [1, 2, 3, 4, 5]:
        k = f"E1_g{N}_r{r}"
        sl = E1[k]["slack"]
        if sl["slack"] < 0:
            continue
        p = P("E1", k)
        cp = pair("E1", k, "full__vs__shortest")
        if cp["a_only"] + cp["b_only"] == 0:
            ci = "---"
        else:
            ci = f"{cp['diff_pp']:+.2f} [{cp['ci_lo_pp']:+.2f}, {cp['ci_hi_pp']:+.2f}]"
        hc = SU.headroom_ci("E1", k, "full")
        cap = "---" if hc is None else f"{hc[0]:.1f} [{hc[1]:.1f}, {min(hc[2], 100):.1f}]"
        rows.append(f"{N}$\\times${N} & {r} & {sfmt(sl['slack'])} & {sl['n_viable']} & {1000 * margin(N, r):.1f} & "
                    f"{pc(p['shortest']['sr'], 2)} & {pc(p['baseline']['sr'], 2)} & {pc(p['full']['sr'], 2)} & "
                    f"{pc(p['full_hop']['sr'], 2)} & {pc(p['dijkstra']['sr'], 2)} & {pc(p['oracle']['sr'], 2)} & "
                    f"{ci} & {cap} \\\\")
zero = []
for N in [4, 5, 6, 7, 8]:
    rs = [r for r in range(1, 6) if E1[f"E1_g{N}_r{r}"]["slack"]["slack"] < 0]
    if rs:
        zero.append(f"{N}$\\times${N}, $r\\le{max(rs)}$")
tab = r"""\begin{table*}[!t]
\caption{Purification $\times$ routing: success rate (\%) for corner-to-corner requests, $p=5\%$, $q=5\%$/km, $n=\nOne$ paired trials per row.}
\label{tab:headline}
\centering
\footnotesize
\setlength{\tabcolsep}{3.3pt}
\begin{tabular}{@{}ccrrrrrrrrrcc@{}}
\toprule
Grid & $r$ & $s$ & $|\mathcal V|$ & $\delta\,(10^{-3})$ & BFS & $F^3/d$ & PG & PG-hop & Dijkstra & Oracle & PG$-$BFS (pp) [95\% CI] & Gap closed (\%) [95\% CI] \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}

\smallskip
\parbox{\textwidth}{\footnotesize Configurations not listed have $s=-1$ ($|\mathcal V|=0$) and 0\% success for every policy: """ + "; ".join(zero) + r""". $\delta$: distance of the nearest $F^*(k)$ from $F_{\rm th}$, $\min(F^*(s)-F_{\rm th},\,F_{\rm th}-F^*(s+1))$. Dijkstra = Dijkstra($-\log F$); Dijkstra($-\log w$), Q-CAST EXT$\times F$ and the oracle succeed on identical trials in every row, and Q-CAST EXT on the same trials as BFS. Gap closed $=(\mathrm{SR}_{\rm PG}-\mathrm{SR}_{\rm BFS})/(\mathrm{SR}_{\rm Oracle}-\mathrm{SR}_{\rm BFS})$ with a 95\% interval (exact Clopper--Pearson where the policies are nested trial by trial, paired bootstrap otherwise). Differences use paired Wald intervals; ``---'': no discordant trials.}
\end{table*}
"""
open("paper/tab_headline.tex", "w").write(tab)

# ---------------------------------------------------------------- Table: ablation (Holm-adjusted)
A = R["E2"]["E2_g5_r3"]
ap = A["policies"]
order = [("shortest", "BFS (reference)"), ("baseline", r"$F^3/d$: $\alpha{=}3$, $\beta{=}1$"),
         ("beta_only", r"$\beta{=}0.75$"), ("alpha_only", r"$\beta{=}0.75$ + adaptive $\alpha$"),
         ("t_only", r"$\beta{=}0.75$ + trajectory $T$"), ("alpha_t", r"$\beta{=}0.75$ + $\alpha$ + $T$"),
         ("cheb_only", r"$\beta{=}0.75$, Chebyshev $d$"), ("m_only", r"$\beta{=}0.75$ + $M$"), ("alpha_m", r"$\beta{=}0.75$ + $\alpha$ + $M$"),
         ("m_t", r"$\beta{=}0.75$ + $M$ + $T$"), ("full", r"\textbf{PG} ($\beta{=}0.75$, $\alpha$, $M$)"),
         ("full_t", r"PG + $T$"), ("full_hop", r"PG-hop ($d\to H$)"),
         ("dijkstra", r"Dijkstra($-\log F$)"), ("oracle", "Exact oracle")]
fam = [k for k, _ in order if k not in ("shortest", "baseline", "full", "full_t", "dijkstra", "oracle")]
fam += ["full", "full_t", "dijkstra", "oracle"]
w1, l1, p1 = paired_np("E2", "E2_g5_r3", "alpha_t", "t_only")
w2, l2, p2 = paired_np("E2", "E2_g5_r3", "m_only", "m_t")
praw = [A["paired"][f"{k}__vs__baseline"]["mcnemar_p"] for k in fam] + [p1, p2]
adj = holm(praw)
padj = dict(zip(fam, adj[:len(fam)]))
NFAM = len(praw)
rows = []
for key, lab in order:
    s = ap[key]
    if key == "baseline":
        d, cnt = "ref.", "---"
    elif key == "shortest":
        cp = A["paired"]["baseline__vs__shortest"]
        d, cnt = f"$-${cp['diff_pp']:.2f}", "---"
    else:
        cp = A["paired"][f"{key}__vs__baseline"]
        d = f"{cp['diff_pp']:+.2f} [{cp['ci_lo_pp']:+.2f}, {cp['ci_hi_pp']:+.2f}]"
        cnt = f"{cp['a_only']}/{cp['b_only']} ({pfmt(padj[key])})"
    rows.append(f"{lab} & {pc(s['sr'], 2)} & {d} & {cnt} \\\\")
tab = r"""\begin{table}[!t]
\caption{Ablation at 5$\times$5, $r=3$ ($n=\nAbl$ paired trials).}
\label{tab:ablation}
\centering
\scriptsize
\setlength{\tabcolsep}{2.2pt}
\begin{tabular}{@{}lrrc@{}}
\toprule
Policy & SR\,\% & $\Delta$ vs $F^3/d$ (pp) & W/L ($P_{\rm Holm}$) \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}

\smallskip
\parbox{\columnwidth}{\scriptsize SR: success rate (Wilson intervals in Fig.~\ref{fig:ablation}a). $\Delta$: paired difference with 95\% Wald interval. W/L: trials the policy succeeds and $F^3/d$ fails, and the reverse; $P_{\rm Holm}$: exact McNemar test, Holm-adjusted over one family of """ + str(NFAM) + r""" tests (these and the two interaction tests in Section~\ref{sec:ablation}).}
\end{table}
"""
open("paper/tab_ablation.tex", "w").write(tab)
for key, nm in [("beta_only", "Beta"), ("m_only", "Monly"), ("m_t", "MT"), ("t_only", "Tonly")]:
    mac("abl" + nm, f"{A['paired'][f'{key}__vs__baseline']['diff_pp']:.2f}")
    mac("abl" + nm + "SR", pc(ap[key]["sr"], 2))
mac("ablChebL", A["paired"]["cheb_only__vs__baseline"]["b_only"])
mac("tOnlyDiff", f"{abs(100 * (ap['t_only']['sr'] - ap['beta_only']['sr'])):.2f}")
# interaction tests (raw trials), Holm over the two
mac("alphaTWins", w1); mac("alphaTp", f"{adj[-2]:.3f}")
mac("mtLosses", w2); mac("mtp", f"{adj[-1]:.3f}")
mac("nHolm", NFAM)
assert l1 == 0 and l2 == 0
wf, lf, _ = paired_np("E2", "E2_g4_r3", "alpha_only", "beta_only")
mac("alphaFourWins", {1: "one", 2: "two", 3: "three"}.get(wf - lf, str(wf - lf)))
mac("alphaRatio", f"{(ph.clean_F(math.sqrt(2)) / 0.55) ** 3:.1f}")

# ---------------------------------------------------------------- E10 rescuable noise
E10 = R["E10"]
mac("tenIrrelCfg", sum(1 for v in E10.values() if v["slack"]["n_viable"] <= 1))
mac("tenIrrelDisc", sum(v["paired"]["oracle__vs__shortest"]["a_only"] for v in E10.values() if v["slack"]["n_viable"] <= 1))
losses = [v["paired"]["full__vs__shortest"]["b_only"] for v in E10.values()]
mac("tenAdpLossMax", max(losses)); mac("tenAdpLossTot", sum(losses))
mac("dijDiscTen", sum(v["paired"]["oracle__vs__dijkstra"]["a_only"] + v["paired"]["oracle__vs__dijkstra"]["b_only"] for v in E10.values()))

# ---------------------------------------------------------------- E11 decoupled noise
E11 = R["E11"]
ss = {pp: E11[f"E11a_g5_p{pp:02d}"]["slack"]["slack"] for pp in range(1, 11)}
mac("elevenFiveSlackOne", ss[1])
mac("elevenFiveFirstZero", min(pp for pp, s in ss.items() if s == 0))
mac("elevenFiveFirstInf", min(pp for pp, s in ss.items() if s < 0))
b1, b10 = E11["E11b_g5_q01"]["policies"], E11["E11b_g5_q10"]["policies"]
mac("elevenBfsHi", pc(b1["shortest"]["sr"])); mac("elevenBfsLo", pc(b10["shortest"]["sr"]))
mac("elevenHeadLo", f"{100 * (b1['oracle']['sr'] - b1['shortest']['sr']):.1f}")
mac("elevenHeadHi", f"{100 * (b10['oracle']['sr'] - b10['shortest']['sr']):.1f}")

# ---------------------------------------------------------------- design law + E13
maps = DL["slack_maps_T2_0.1"]["maps"]
rs = DL["slack_maps_T2_0.1"]["rounds"]
mac("latFourRThree", maps["half_R1000"]["4"][rs.index(3)])
mac("latFourRFour", maps["half_R1000"]["4"][rs.index(4)])
mac("latFourRFive", sfmt(maps["half_R1000"]["4"][rs.index(5)]).strip("$"))
mac("latFiveRThree", maps["half_R1000"]["5"][rs.index(3)])


def dl(mem, rate, N):
    return DL["min_T2"][f"{mem}|{rate}|{N}|1"]


def t2fmt(x):
    return f"{x:.2f}" if x < 1 else f"{x:.1f}"


for rate, nm in [("inf", "Inf"), ("10000", "Tenk"), ("1000", "Onek"), ("100", "Hundred")]:
    e = dl("half", rate, 5)
    mac("dlFive" + nm, t2fmt(e["best_T2"]))
    mac("dlFive" + nm + "R", e["best_r"])
mac("dlRatio", f"{dl('half', '100', 5)['best_T2'] / dl('half', '1000', 5)['best_T2']:.1f}")
mac("dlFiveHundredDeph", t2fmt(dl("deph2", "100", 5)["best_T2"]))
mac("dlFiveHundredDepol", t2fmt(dl("depol2", "100", 5)["best_T2"]))
ce_ = DL["channel_edge"]
_mt = DL["min_T2"]
_ks = [k for k in _mt if k.startswith("half|") and k.endswith("|5|1") and _mt[k]["best_T2"]]
for _m, _nm in (("deph2", "Deph"), ("depol2", "Depol")):
    _r = [_mt[k.replace("half", _m)]["best_T2"] / _mt[k]["best_T2"] for k in _ks]
    mac(f"chanFac{_nm}Lo", f"{min(_r):.1f}"); mac(f"chanFac{_nm}Hi", f"{max(_r):.1f}")
ceq = DL["channel_equiv_T2"]
mac("chanDephLo", f"{ceq['deph2']['lo']:.2f}"); mac("chanDephHi", f"{ceq['deph2']['hi']:.2f}")
mac("chanDepolLo", f"{ceq['depol2']['lo']:.2f}"); mac("chanDepolHi", f"{ceq['depol2']['hi']:.2f}")
assert ce_["deph2_T0.2"][2:] == [4, 6, 7, 8] and ce_["depol2_T0.3"][2:] == [4, 6, 7, 8] and ce_["half_T0.1"][2:] == [5, 6, 7, 8]
ksw = DL["kappa_sweep"]
mac("kapLo", t2fmt(ksw["0.5|half|inf"]["best_T2"])); mac("kapHi", t2fmt(ksw["5|half|inf"]["best_T2"]))
mac("kapLoOnek", t2fmt(ksw["0.5|half|1000"]["best_T2"])); mac("kapHiOnek", t2fmt(ksw["5|half|1000"]["best_T2"]))
pl = DL["latency_all_links_depol2"]
mac("pessFiveHundred", t2fmt(pl["100|5"]["best_T2"])); mac("pessFiveOnek", t2fmt(pl["1000|5"]["best_T2"]))
mac("pessFiveOnekR", pl["1000|5"]["best_r"])
mac("optFiveOnekDepol", t2fmt(dl("depol2", "1000", 5)["best_T2"])); mac("optFiveOnekDepolR", dl("depol2", "1000", 5)["best_r"])
E13 = R["E13"]
mac("nThirteen", len(E13))
mac("thirteenDisc", sum(v["paired"]["oracle__vs__shortest"]["a_only"] for v in E13.values() if v["slack"]["n_viable"] <= 1))
assert sum(v["paired"]["oracle__vs__dijkstra"]["a_only"] + v["paired"]["oracle__vs__dijkstra"]["b_only"] for v in E13.values()) == 0

# ---------------------------------------------------------------- delivery rate (from E13, finite R)
from qunet_tqe import purify_cost as _pc
_phd = Physics()
CR = {r: _pc(_phd.clean_F(math.sqrt(2)), r)[0] for r in range(1, 6)}
KAP = 0.002
rate_rows, RATE = [], {}
for N in [4, 5, 6]:
    hs = N - 1
    Dmin = math.sqrt(2) * hs
    for r in [1, 2, 3, 4]:
        for Rg in [1000, 10000]:
            v = E13[f"E13_g{N}_r{r}_R{Rg}"]
            s_ = v["slack"]["slack"]
            if s_ < 0:
                continue
            P_ = v["policies"]
            gen = {p: P_[p]["sr"] * Rg / CR[r] for p in ("shortest", "full", "oracle")}
            sig = {p: P_[p]["sr"] / (CR[r] / Rg + KAP * Dmin) for p in ("shortest", "full", "oracle")}
            RATE[(N, r, Rg)] = (s_, gen, sig)
            rate_rows.append(f"{N}$\\times${N} & {r} & {Rg // 1000} & {sfmt(s_)} & {CR[r]:.1f} & "
                             f"{sig['shortest']:.0f} & {sig['full']:.0f} & {sig['oracle']:.0f} & "
                             f"{gen['shortest']:.0f} & {gen['full']:.0f} & {gen['oracle']:.0f} \\\\")
tab = r"""\begin{table}[!t]
\caption{Delivery rate of pairs meeting $F_{\rm th}$ (pairs/s), first-order estimates for BBPSSW from the Monte Carlo runs with finite generation rate $R$ (baseline memory map, $T_2=0.1$\,s, $n=\nMain$). Rows with $s=-1$ (no deliveries) are omitted; all $R=300$\,Hz runs have $s=-1$.}
\label{tab:rate}
\centering
\scriptsize
\setlength{\tabcolsep}{2.2pt}
\begin{tabular}{@{}ccccrrrrrrr@{}}
\toprule
 & & & & & \multicolumn{3}{c}{one at a time} & \multicolumn{3}{c}{multiplexed ceiling} \\
\cmidrule(lr){6-8}\cmidrule(lr){9-11}
Grid & $r$ & $R$ (kHz) & $s$ & $C_r^{\rm dg}$ & BFS & PG & Oracle & BFS & PG & Oracle \\
\midrule
""" + "\n".join(rate_rows) + r"""
\bottomrule
\end{tabular}

\smallskip
\parbox{\columnwidth}{\scriptsize One at a time: $\mathrm{SR}/(C_r/R+\kappa D_{\min})$, the rate with one end-to-end attempt in flight at a time ($D_{\min}=\sqrt2\,h^*$\,km, so detours make it slightly optimistic for PG and the oracle). Multiplexed ceiling: $\mathrm{SR}\cdot R/C_r$, attempts limited only by the slowest link's raw-pair supply, which needs about $1+R\kappa D/C_r$ attempts in flight, each needing at least $r+1$ memories per link end. $C_r^{\rm dg}$: raw pairs per purified diagonal link.}
\end{table}
"""
open("paper/tab_rate.tex", "w").write(tab)
_g = lambda N, r, Rg, which, p: RATE[(N, r, Rg)][1 if which == "gen" else 2][p]
mac("rateFourTwoGen", f"{_g(4, 2, 10000, 'gen', 'oracle'):.0f}")
mac("rateFourThreeGen", f"{_g(4, 3, 10000, 'gen', 'oracle'):.0f}")
mac("rateFourTwoSig", f"{_g(4, 2, 10000, 'sig', 'oracle'):.0f}")
mac("rateFourThreeSig", f"{_g(4, 3, 10000, 'sig', 'oracle'):.0f}")
mac("rateFiveBfsSig", f"{_g(5, 3, 10000, 'sig', 'shortest'):.0f}")
mac("rateFivePgSig", f"{_g(5, 3, 10000, 'sig', 'full'):.0f}")
mac("rateFiveOrSig", f"{_g(5, 3, 10000, 'sig', 'oracle'):.0f}")
mac("rateFiveFourGen", f"{_g(5, 4, 10000, 'gen', 'oracle'):.0f}")
mac("rateFiveThreeGen", f"{_g(5, 3, 10000, 'gen', 'oracle'):.0f}")
mac("rateFourThreeBfsSig", f"{_g(4, 3, 10000, 'sig', 'shortest'):.0f}")
mac("rateFourTwoSigOnek", f"{_g(4, 2, 1000, 'sig', 'oracle'):.0f}")
mac("rateFourThreeSigOnek", f"{_g(4, 3, 1000, 'sig', 'oracle'):.0f}")
assert _g(4, 3, 10000, 'sig', 'shortest') < _g(4, 2, 10000, 'sig', 'oracle') < _g(4, 3, 10000, 'sig', 'full')
assert _g(4, 2, 1000, 'sig', 'oracle') > _g(4, 3, 1000, 'sig', 'oracle')
for (N_, r_, Rg_) in RATE:
    if (N_, r_ - 1, Rg_) in RATE:
        assert _g(N_, r_ - 1, Rg_, 'gen', 'oracle') >= _g(N_, r_, Rg_, 'gen', 'oracle')   # "fewest rounds always win" on the ceiling
assert _g(4, 2, 10000, 'gen', 'oracle') > _g(4, 3, 10000, 'gen', 'oracle')
assert _g(4, 3, 10000, 'sig', 'oracle') > _g(4, 2, 10000, 'sig', 'oracle')

# ---------------------------------------------------------------- coherence design table
T2S = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]


def minT2(N, r, pol, thr=0.9):
    for T in T2S:
        if R["E4"][f"E4_g{N}_r{r}_T{T:g}"]["policies"][pol]["sr"] >= thr:
            return T
    return None


def fmtT(T):
    if T is None:
        return r"$>5$\,s"
    return f"{T * 1000:g}\\,ms" if T < 1 else f"{T:g}\\,s"


rows = []
for N in [4, 5, 6, 7]:
    cells = [fmtT(minT2(N, r, "oracle")) for r in [1, 2, 3, 4]]
    bmax = max(R["E4"][f"E4_g{N}_r{r}_T{T:g}"]["policies"]["shortest"]["sr"] for r in [1, 2, 3, 4] for T in T2S)
    rows.append(f"{N}$\\times${N} & " + " & ".join(cells) + f" & {pc(bmax)} \\\\")
mac("bfsMaxTtwo", pc(max(v["policies"]["shortest"]["sr"] for v in R["E4"].values())))
tab = r"""\begin{table}[!t]
\caption{Smallest swept $T_2$ at which the oracle reaches $\geq$90\% success, and the highest success of shortest-path routing in the sweep ($R=\infty$, $n=1000$ per cell).}
\label{tab:design}
\centering
\footnotesize
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{@{}lccccc@{}}
\toprule
 & \multicolumn{4}{c}{min.\ $T_2$, oracle} & BFS max \\
\cmidrule(lr){2-5}
Grid & $r=1$ & $r=2$ & $r=3$ & $r=4$ & SR\,\% \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}

\smallskip
\parbox{\columnwidth}{\footnotesize Swept: $T_2\in\{10,20,50,100,200,500\}$\,ms and $\{1,2,5\}$\,s; ``$>5$\,s'': not reached.}
\end{table}
"""
open("paper/tab_design.tex", "w").write(tab)
best = max(((R["E4"][k]["policies"]["oracle"]["sr"] - R["E4"][k]["policies"]["shortest"]["sr"]), k) for k in R["E4"])
mac("tTwoPeak", f"{100 * best[0]:.1f}")
mac("tTwoDisc", sum(v["paired"]["oracle__vs__shortest"]["a_only"] for v in R["E4"].values() if v["slack"]["n_viable"] <= 1))
mac("nTtwoCfg", len(R["E4"]))

# ---------------------------------------------------------------- gate noise table
rows = []
for r in [3, 4]:
    for e in [0.0, 0.001, 0.002, 0.005, 0.01]:
        v = R["E8"][f"E8_g5_r{r}_e{e:g}"]
        p = v["policies"]
        sl = v["slack"]
        rows.append(f"{r} & {100 * e:g} & {sfmt(sl['slack'])} & {sl['n_viable']} & {pc(p['shortest']['sr'], 2)} & "
                    f"{pc(p['full']['sr'], 2)} & {pc(p['oracle']['sr'], 2)} \\\\")
tab = r"""\begin{table}[!t]
\caption{Two-qubit gate error $\epsilon$ during purification moves the threshold (5$\times$5, $p=5\%$, $n=\nMain$).}
\label{tab:gate}
\centering
\footnotesize
\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}ccrrrrr@{}}
\toprule
$r$ & $\epsilon$ (\%) & $s$ & $|\mathcal V|$ & BFS & PG & Oracle \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\end{table}
"""
open("paper/tab_gate.tex", "w").write(tab)
for r in [3, 4]:
    for e, nm in [(0.0, "Zero"), (0.001, "One"), (0.002, "Two"), (0.005, "Five"), (0.01, "Ten")]:
        mac("gateS" + "xxxTF"[r] + nm, R["E8"][f"E8_g5_r{r}_e{e:g}"]["slack"]["slack"])

# ---------------------------------------------------------------- heterogeneous (development E5, held-out E12)


def classes(blk):
    cls = {"0": [], "1": [], "2": []}
    for k, v in R[blk].items():
        m = v["slack"]["n_viable"]
        cls["0" if m == 0 else ("1" if m == 1 else "2")].append(v)
    return cls


def worse(vs, pol):
    return sum(1 for v in vs if v["paired"][f"{pol}__vs__shortest"]["diff_pp"] < -2)


def capmed(vs, q=50):
    hc = [(v["policies"]["full_hop"]["sr"] - v["policies"]["shortest"]["sr"]) /
          (v["policies"]["oracle"]["sr"] - v["policies"]["shortest"]["sr"])
          for v in vs if v["policies"]["oracle"]["sr"] - v["policies"]["shortest"]["sr"] > 0.01]
    return 100 * np.percentile(hc, q)


rows = []
lab = {"0": r"$|\mathcal V|=0$", "1": r"$|\mathcal V|=1$", "2": r"$|\mathcal V|\ge2$"}
for blk, name in [("E5", "Development (1--6)"), ("E12", "Held out (7--12)")]:
    cls = classes(blk)
    first = True
    for g in ["0", "1", "2"]:
        vs = cls[g]
        if not vs:
            continue
        mean = lambda pol: np.mean([100 * v["policies"][pol]["sr"] for v in vs])
        rows.append(f"{name if first else ''} & {lab[g]} & {len(vs)} & {mean('shortest'):.1f} & {mean('baseline'):.1f} & "
                    f"{mean('full'):.1f} & {mean('full_hop'):.1f} & {mean('dijkstra'):.1f} & {mean('oracle'):.1f} & "
                    f"{worse(vs, 'baseline')} / {worse(vs, 'full')} / {worse(vs, 'full_hop')} \\\\")
        first = False
    if blk == "E5":
        rows.append(r"\midrule")
tab = r"""\begin{table*}[!t]
\caption{Random geometric topologies (36 nodes each; source--destination pairs stratified by hop distance 2--6; $r\in\{2,3,4\}$; $n=1000$ paired trials per case). Mean success rate (\%) by viable-path class.}
\label{tab:hetero}
\centering
\footnotesize
\begin{tabular}{@{}llrrrrrrrc@{}}
\toprule
Topologies & Class & Cases & BFS & $F^3/d$ & PG & PG-hop & Dijkstra & Oracle & $>$2\,pp below BFS$^\dagger$ \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}

\smallskip
\parbox{\textwidth}{\footnotesize $^\dagger$Number of cases in which $F^3/d$ / PG / PG-hop is more than 2\,pp below BFS. Dijkstra = Dijkstra($-\log F$).}
\end{table*}
"""
open("paper/tab_hetero.tex", "w").write(tab)
c5, c12 = classes("E5"), classes("E12")
mac("nHetCases", len(R["E5"])); mac("nHeldCases", len(R["E12"]))
mac("nHetOne", len(c5["1"]))
mac("hetWorseFull", worse(c5["2"], "full")); mac("hetWorseFd", worse(c5["2"], "baseline"))
mac("hetWorseHop", worse(c5["2"], "full_hop")); mac("hetWorseHopOne", worse(c5["1"], "full_hop"))
mac("heldWorseHop", worse(c12["1"] + c12["2"], "full_hop"))
mac("heldWorseFull", worse(c12["1"] + c12["2"], "full")); mac("heldWorseFd", worse(c12["1"] + c12["2"], "baseline"))
mac("hetHopCapMed", f"{capmed(c5['2']):.0f}")
mac("heldHopCapMed", f"{capmed(c12['2']):.0f}"); mac("heldHopCapPten", f"{capmed(c12['2'], 10):.0f}")
T = list(R["E5_topologies"].values()) + list(R["E12_topologies"].values())
mac("hetDegLo", f"{min(t['mean_deg'] for t in T):.1f}"); mac("hetDegHi", f"{max(t['mean_deg'] for t in T):.1f}")
_lens = [l for ts in range(1, 13) for l in Topology.geometric(36, 5.0, 1.4, ts).elen]
mac("hetLenLo", f"{min(_lens):.2f}"); mac("hetLenHi", f"{max(_lens):.2f}")
mac("hetLongFrac", f"{100 * np.mean([l > 1.4 for l in _lens]):.1f}")
# Prop 1 on heterogeneous: |V|<=1 -> oracle never beats BFS; Dijkstra == oracle
for blk in ["E5", "E12"]:
    for v in R[blk].values():
        if v["slack"]["n_viable"] <= 1:
            assert v["paired"]["oracle__vs__shortest"]["a_only"] == 0

# ---------------------------------------------------------------- robustness
e7 = R["E7"]
mac("attFiveFifty", pc(e7["E7_g5_L50"]["policies"]["oracle"]["sr"], 2))
for N, nm in [(4, "Four"), (5, "Five")]:
    for L, ln in [(50, "Fifty"), (100, "Hundred")]:
        s, _ = detour_slack(Topology.grid(N), Physics(rounds=3, att_len=float(L)), 0, N * N - 1)
        mac(f"att{nm}S{ln}", s)
mac("attFourAdpDrop", f"{100 * (e7['E7_g4_L100']['policies']['full']['sr'] - e7['E7_g4_L50']['policies']['full']['sr']):.2f}")
e6 = R["E6"]
flat = [100 * v["policies"]["full"]["sr"] for k, v in e6.items()
        if k.startswith(("E6_k_alpha", "E6_tau_mem")) or (k.startswith("E6_beta") and float(k.split("_")[-1]) <= 1.0)]
assert max(flat) - min(flat) < 1e-9, flat
mac("sensFlat", f"{flat[0]:.2f}")
mac("sensBetaTop", pc(e6["E6_beta_1.125"]["policies"]["full"]["sr"], 2))
g = {100 * v["policies"]["full_t"]["sr"] for k, v in e6.items() if k.startswith("E6_gamma")}
assert len(g) == 1
mac("sensGamma", f"{g.pop():.2f}")
e9 = R["E9"]
mac("loadAdpZero", pc(e9["E9_u0"]["policies"]["full"]["sr"], 2))
mac("loadAdpTen", pc(e9["E9_u10"]["policies"]["full"]["sr"], 2))
mac("loadFdZero", pc(e9["E9_u0"]["policies"]["baseline"]["sr"], 2))
mac("loadFdTen", pc(e9["E9_u10"]["policies"]["baseline"]["sr"], 2))
Z = SU.trials("E9")
pols = [str(x) for x in Z["E9_u0__policies"]]
a = Z["E9_u10__succ"][:, pols.index("baseline")]
b = Z["E9_u0__succ"][:, pols.index("baseline")]
from scipy import stats as sst
w, l = int(np.sum(a & ~b)), int(np.sum(~a & b))
_p = float(min(1.0, 2 * sst.binom.cdf(min(w, l), w + l, 0.5)))
mac("loadFdP", f"={_p:.3f}" if _p >= 1e-3 else r"<10^{-3}")
a2 = Z["E9_u10__succ"][:, pols.index("full")]; b2 = Z["E9_u0__succ"][:, pols.index("full")]
w2_, l2_ = int(np.sum(a2 & ~b2)), int(np.sum(~a2 & b2))
mac("loadAdpP", f"{float(min(1.0, 2 * sst.binom.cdf(min(w2_, l2_), w2_ + l2_, 0.5))):.2f}")

# ---------------------------------------------------------------- physics
bb = PV["bbpssw"]
mac("physErrModel", sci(max(abs(r["err_model"]) for r in bb)))
mac("physErrSwap", sci(max(abs(r["err"]) for r in PV["swap"])))
ge = PV["gate_noise_sim_vs_dm"]
mac("physErrGate", sci(ge) if ge > 0 else r"10^{-16}")
mac("physErrMem", sci(max(PV["memory"]["depol2"], PV["memory"]["deph2"])))
mac("physHalfPure", sci(PV["memory"]["half_pure_phi_plus"]))
mac("physHalfDev", f"{PV['memory']['half_minus_onequbit_dephasing_max']:.3f}")
gn = {row["eps"]: row["F_rounds"] for row in PV["gate_noise"]}
mac("gateThreeIdeal", f"{gn[0.0][3]:.4f}")
mac("gateThreeHalf", f"{gn[0.005][3]:.4f}")
mac("gateThreeOne", f"{gn[0.01][3]:.4f}")
cost = R["cost"]
mac("costTwo", f"{cost['r2']['card']:.1f}")
mac("costThree", f"{cost['r3']['card']:.1f}")
mac("costFour", f"{cost['r4']['card']:.1f}")
mac("fCleanAx", f"{cost['r0']['F_card']:.4f}")
mac("fCleanDg", f"{cost['r0']['F_diag']:.4f}")
mac("fThreeAx", f"{cost['r3']['F_card']:.4f}")
mac("fThreeDg", f"{cost['r3']['F_diag']:.4f}")
mac("noisyMaxFive", f"{purify(0.55, 5):.3f}")
mac("noisyMaxSix", f"{purify(0.55, 6):.3f}")
from qunet_tqe import bbpssw_round
_ph3 = Physics(rounds=3)
_wc, _wd = DLM.wcd(_ph3)
_f1 = DLM.fstar(_ph3, 6, 1, _wc, _wd)
mac("mpSixFone", f"{_f1:.3f}"); mac("mpSixOut", f"{bbpssw_round(_f1)[0]:.3f}")
_minclean = min(Physics(rounds=r, eps_gate=e).purify(Physics().clean_F(math.sqrt(2)))
                for r in range(1, 6) for e in [0.0, 0.001, 0.002, 0.005, 0.01])
mac("minCleanPur", f"{_minclean:.3f}")
mac("fnMaxRescue", "0.90")

with open("paper/numbers.tex", "w") as f:
    f.write("% generated by make_tables.py from results_tqe/ -- do not edit\n")
    for k, v in M.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(f"{len(M)} macros; tables written")
