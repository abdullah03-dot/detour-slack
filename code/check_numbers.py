"""check_numbers.py -- independent consistency checks for the paper.

[1] every success count and paired count in study_tqe.json against the raw
    per-trial arrays (results_tqe/trials/*.npz), all blocks;
[2] headline macros recomputed directly from raw trials;
[2b] every "never / identical / zero" claim in the prose, recomputed from raw trials;
[3] numeric literals typed directly into the prose, listed for manual review.
"""
import json
import re

import numpy as np

R = json.load(open("results_tqe/study_tqe.json"))
mac = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", open("paper/numbers.tex").read()))
BLOCKS = [b for b in R if b.startswith("E") and "_" not in b]
Z = {b: np.load(f"results_tqe/trials/{b}.npz") for b in BLOCKS}


def S(b, k):
    return Z[b][k + "__succ"], [str(p) for p in Z[b][k + "__policies"]]


# [1]
bad = 0
for b in BLOCKS:
    for k, v in R[b].items():
        s, pols = S(b, k)
        for j, p in enumerate(pols):
            if int(s[:, j].sum()) != v["policies"][p]["k"]:
                bad += 1; print("MISMATCH k", b, k, p)
        for name, c in v["paired"].items():
            a, c2 = name.split("__vs__")
            x, y = s[:, pols.index(a)], s[:, pols.index(c2)]
            if int(np.sum(x & ~y)) != c["a_only"] or int(np.sum(~x & y)) != c["b_only"]:
                bad += 1; print("MISMATCH paired", b, k, name)
print(f"[1] summary JSON vs raw per-trial arrays ({len(BLOCKS)} blocks): {'OK' if bad == 0 else f'{bad} mismatches'}")

# [2]
s, pols = S("E1", "E1_g5_r3")
sr = {p: 100 * s[:, pols.index(p)].mean() for p in pols}
want = {"bfsFive": f"{sr['shortest']:.2f}", "fdFive": f"{sr['baseline']:.2f}", "adpFive": f"{sr['full']:.2f}",
        "orFive": f"{sr['oracle']:.2f}", "dijFive": f"{sr['dijkstra']:.2f}",
        "headFive": f"{sr['oracle'] - sr['shortest']:.2f}",
        "capFive": f"{100 * (sr['full'] - sr['shortest']) / (sr['oracle'] - sr['shortest']):.1f}",
        "locFive": f"{sr['oracle'] - sr['full']:.2f}"}
b2 = [(m, mac[m], v) for m, v in want.items() if mac[m] != v]
for x in b2:
    print("MACRO MISMATCH", *x)
print(f"[2] headline macros recomputed from raw trials: {'OK' if not b2 else f'{len(b2)} mismatches'}")


# [2b]
def col(b, k, p):
    s, pols = S(b, k)
    return s[:, pols.index(p)]


def nv(b, k):
    return R[b][k]["slack"]["n_viable"]


grid = ["E1", "E3", "E4", "E8", "E10", "E11", "E13"]
bimodal_grid = ["E1", "E3", "E4", "E8", "E11", "E13"]
claims = {}
claims["|V|<=1: oracle never beats BFS (all grid blocks)"] = all(
    not np.any(col(b, k, "oracle") & ~col(b, k, "shortest")) for b in grid for k in R[b] if nv(b, k) <= 1)
claims["|V|<=1: oracle never beats BFS (random topologies)"] = all(
    not np.any(col(b, k, "oracle") & ~col(b, k, "shortest")) for b in ["E5", "E12"] for k in R[b] if nv(b, k) <= 1)
claims["s>=1: oracle beats BFS in every grid configuration"] = all(
    col(b, k, "oracle").mean() > col(b, k, "shortest").mean() for b in grid for k in R[b] if R[b][k]["slack"]["slack"] >= 1)
claims["bimodal: oracle == Dijkstra trial by trial (all blocks with both)"] = all(
    np.array_equal(col(b, k, "oracle"), col(b, k, "dijkstra")) for b in ["E1", "E2", "E3", "E5", "E11", "E12", "E13"]
    for k in R[b] if "dijkstra" in S(b, k)[1])
claims["E1: oracle == Dijkstra(-log w) == EXTxF; EXT == BFS"] = all(
    np.array_equal(col("E1", k, "oracle"), col("E1", k, "dijkstra_w")) and
    np.array_equal(col("E1", k, "oracle"), col("E1", k, "qcast_ext_f")) and
    np.array_equal(col("E1", k, "qcast_ext"), col("E1", k, "shortest")) for k in R["E1"])
claims["E1 s<=0: all sensible policies identical to BFS"] = all(
    np.array_equal(col("E1", k, p), col("E1", k, "shortest")) for k in R["E1"] if R["E1"][k]["slack"]["slack"] <= 0
    for p in ["baseline", "full", "full_hop", "dijkstra", "dijkstra_w", "qcast_ext", "qcast_ext_f", "oracle"])
claims["bimodal grids: Adaptive never loses to BFS"] = all(
    not np.any(col(b, k, "shortest") & ~col(b, k, "full")) for b in bimodal_grid for k in R[b] if "full" in S(b, k)[1])
claims["E10: Adaptive does lose some trials to BFS"] = sum(
    int(np.sum(col("E10", k, "shortest") & ~col("E10", k, "full"))) for k in R["E10"]) == int(mac["tenAdpLossTot"])
claims["E10: Dijkstra != oracle on exactly the stated number of trials"] = sum(
    int(np.sum(col("E10", k, "oracle") != col("E10", k, "dijkstra"))) for k in R["E10"]) == int(mac["dijDiscTen"])
claims["E2: alpha_only == beta_only at 5x5 and 6x6"] = all(
    np.array_equal(col("E2", k, "alpha_only"), col("E2", k, "beta_only")) for k in ["E2_g5_r3", "E2_g6_r4"])
claims["E2: m_only == full at 5x5 and 6x6 (text scope)"] = all(
    np.array_equal(col("E2", k, "m_only"), col("E2", k, "full")) for k in ["E2_g5_r3", "E2_g6_r4"])
claims["E2 5x5: alpha_t beats t_only, never loses"] = (
    int(np.sum(col("E2", "E2_g5_r3", "alpha_t") & ~col("E2", "E2_g5_r3", "t_only"))) == int(mac["alphaTWins"]) and
    not np.any(col("E2", "E2_g5_r3", "t_only") & ~col("E2", "E2_g5_r3", "alpha_t")))
claims["E2 5x5: m_t loses to m_only, never wins"] = (
    int(np.sum(col("E2", "E2_g5_r3", "m_only") & ~col("E2", "E2_g5_r3", "m_t"))) == int(mac["mtLosses"]) and
    not np.any(col("E2", "E2_g5_r3", "m_t") & ~col("E2", "E2_g5_r3", "m_only")))
claims["E12: Adaptive-hop never >2pp below BFS"] = all(
    100 * (col("E12", k, "full_hop").mean() - col("E12", k, "shortest").mean()) >= -2 for k in R["E12"])
claims["E11b: slack constant in q for each grid"] = all(
    len({R["E11"][f"E11b_g{N}_q{q:02d}"]["slack"]["slack"] for q in range(1, 11)}) == 1 for N in [4, 5, 6])
claims["E5/E12: every Adaptive-hop >2pp loss on dev topologies is in |V|=1"] = all(
    nv("E5", k) == 1 for k in R["E5"] if 100 * (col("E5", k, "full_hop").mean() - col("E5", k, "shortest").mean()) < -2)
def share(b, k, p="full"):
    o, r_, a = col(b, k, "oracle").mean(), col(b, k, "shortest").mean(), col(b, k, p).mean()
    return None if o - r_ < 0.005 else 100 * (a - r_) / (o - r_)
sh = [share(b, k) for b in bimodal_grid + ["E2"] for k in R[b] if "full" in S(b, k)[1] and R[b][k]["slack"]["slack"] >= 1]
sh = [x for x in sh if x is not None]
claims["gap closed range over all bimodal routing-sensitive grid configs"] = (
    f"{min(sh):.0f}" == mac["capMin"] and f"{max(sh):.0f}" == mac["capMax"] and len(sh) == int(mac["nCapCfg"]))
sh10 = [share("E10", k) for k in R["E10"] if R["E10"][k]["slack"]["slack"] >= 1]
claims["gap closed range, rescue model"] = f"{min(sh10):.0f}" == mac["capTenMin"] and f"{max(sh10):.0f}" == mac["capTenMax"]
claims["Adaptive-hop == Chebyshev-only at 5x5, 6x6"] = all(
    np.array_equal(col("E2", k, "full_hop"), col("E2", k, "cheb_only")) for k in ["E2_g5_r3", "E2_g6_r4"])
claims["E1 5x5 r3 identical to E2 5x5 r3 (n=5000)"] = np.array_equal(S("E1", "E1_g5_r3")[0][:, S("E1", "E1_g5_r3")[1].index("full")],
                                                                      col("E2", "E2_g5_r3", "full"))
for c, ok in claims.items():
    print(f"[2b] {'OK  ' if ok else 'FAIL'} {c}")

# [3]
tex = open("paper/main.tex").read()
body = tex.split("\\begin{thebibliography}")[0]
body = re.sub(r"\\begin\{(equation\*?|table\*?|tabular)\}.*?\\end\{\1\}", " ", body, flags=re.S)
lits = []
for m in re.finditer(r"(?<![\\\w{.])(\d+(?:\.\d+)?)\s*(\\%|\\,pp|pp|\\,s\b|\\,ms|\\,km|\\,Hz|\\,kHz)", body):
    lits.append(body[max(0, m.start() - 50):m.end() + 5].replace("\n", " "))
print(f"[3] {len(lits)} literal quantities in prose (review against tables/config):")
for l in lits:
    print("   ...", l.strip())
