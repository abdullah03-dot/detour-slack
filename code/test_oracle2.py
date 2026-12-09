import numpy as np
from qunet_tqe import *
from test_oracle import brute
ok_succ = ok_F = n = 0
for N, extra, seeds in [(4, 4, 30), (5, 3, 20), (6, 2, 8)]:
    topo = Topology.grid(N)
    for r in [2, 3, 4]:
        for noise in [0.03, 0.05, 0.08]:
            ph = Physics(noise=noise, rounds=r)
            for seed in range(seeds):
                R = Realisation(topo, ph, seed)
                p, F, succ = Router(R, 0, N*N-1).oracle()
                Fb, pb = brute(R, 0, N*N-1, topo.hops_to(N*N-1)[0] + extra)
                n += 1
                ok_succ += (succ == (Fb >= F_TH))
                ok_F += (Fb < F_TH) or abs(Fb - F) < 1e-12
print(f"success decision exact: {ok_succ}/{n}; fidelity exact whenever a path passes: {ok_F}/{n}", flush=True)
