import time, itertools, numpy as np
from qunet_tqe import *

def brute(R, src, dst, hmax):
    t = R.topo; best = (-1, None)
    hop_rem = t.hops_to(dst)
    def dfs(u, path):
        nonlocal best
        if u == dst:
            F, ok, h = R.evaluate(path)
            if h - 1 > 0 and np.any(R.swap_u[:h-1] < R.phys.p_swap_fail): return
            if F > best[0]: best = (F, list(path))
            return
        for v in t.adj[u]:
            if v in path or len(path) + hop_rem[v] > hmax + 1: continue  # len(path)-1 hops so far +1 + rem
            path.append(v); dfs(v, path); path.pop()
    dfs(src, [src]); return best

if __name__ == "__main__":
    mismatch = 0; ntest = 0
    for N in [4, 5]:
        topo = Topology.grid(N)
        for r in [2, 3]:
            ph = Physics(noise=0.08, rounds=r)
            for seed in range(60):
                R = Realisation(topo, ph, seed)
                rt = Router(R, 0, N*N-1)
                p, F, ok = rt.oracle()
                h0 = topo.hops_to(N*N-1)[0]
                Fb, pb = brute(R, 0, N*N-1, h0 + 4)
                ntest += 1
                # The oracle's success decision must match brute force, and its fidelity must be
                # exact whenever some path passes (when none passes it stops at the fidelity bound
                # and may return any failing path; Section V-C of the paper).
                if (F >= F_TH) != (Fb >= F_TH) or (Fb >= F_TH and abs(Fb - F) > 1e-12):
                    mismatch += 1
                    print("MISMATCH", N, r, seed, F, Fb, p, pb)
    print(f"oracle vs brute force (simple paths, h<=h*+4): {ntest-mismatch}/{ntest} agree "
          f"(success decision; fidelity whenever a path passes)")
    
    # oracle >= every policy per trial
    pols = ["shortest","baseline","full","full_t","dijkstra","dijkstra_w","qcast_ext","qcast_ext_f","highest_fidelity"]
    viol = 0
    for N in [4,5,6]:
        topo = Topology.grid(N); ph = Physics(noise=0.05, rounds=3)
        for s in range(200):
            out = run_trial(topo, ph, 0, N*N-1, 1000+s, pols+["oracle"])
            for p in pols:
                if out[p][1] and not out["oracle"][1]: viol += 1
                if out[p][0] > out["oracle"][0] + 1e-12 and out[p][1]: viol += 1
    print("oracle ceiling violations:", viol)
    
    # timing
    for N in [5,7,8]:
        topo = Topology.grid(N); ph = Physics(noise=0.05, rounds=3 if N<8 else 4)
        t0=time.time()
        for s in range(200): run_trial(topo, ph, 0, N*N-1, s, pols+["oracle"])
        print(N, f"{200/(time.time()-t0):.0f} realisations/s (10 policies each)")
