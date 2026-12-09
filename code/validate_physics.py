"""Exact density-matrix validation of the physical primitives used in qunet_tqe.py.
Replaces ibm_validation.py (whose 'validation' compared the analytic formula with itself).
Outputs results_tqe/physics_validation.json."""
import json, os
import numpy as np
from functools import reduce
from qunet_tqe import bbpssw_round, purify, purify_cost, Physics, noisy_purify_round

def ket(bits):
    v = np.zeros(2 ** len(bits)); v[int(''.join(map(str, bits)), 2)] = 1; return v
phi_p = (ket([0,0]) + ket([1,1])) / np.sqrt(2); phi_m = (ket([0,0]) - ket([1,1])) / np.sqrt(2)
psi_p = (ket([0,1]) + ket([1,0])) / np.sqrt(2); psi_m = (ket([0,1]) - ket([1,0])) / np.sqrt(2)
BELL = [phi_p, psi_m, psi_p, phi_m]
proj = lambda v: np.outer(v, v.conj())
def werner(F): return F * proj(phi_p) + (1 - F) / 3 * (proj(psi_m) + proj(psi_p) + proj(phi_m))
I2 = np.eye(2); X = np.array([[0,1],[1,0]]); Z = np.diag([1,-1]); Y = 1j * X @ Z
P0 = np.diag([1., 0]); P1 = np.diag([0., 1])
kron = lambda *o: reduce(np.kron, o)
def cnot(c, t, n):
    a = [I2] * n; a[c] = P0; b = [I2] * n; b[c] = P1; b[t] = X
    return kron(*a) + kron(*b)
def ptrace_keep(rho, keep, n):
    """partial trace keeping qubits in `keep` (ordered)."""
    rho = rho.reshape([2] * 2 * n)
    idx = list(range(n)); out = [q for q in idx if q not in keep]
    # einsum: trace out 'out' qubits
    letters = 'abcdefghijklmnopqrstuvwxyz'
    row = [letters[i] for i in range(n)]; col = [letters[i + n] if i in keep else letters[i] for i in range(n)]
    res = ''.join(letters[i] for i in keep) + ''.join(letters[i + n] for i in keep)
    r = np.einsum(''.join(row) + ''.join(col) + '->' + res, rho)
    d = 2 ** len(keep); return r.reshape(d, d)
def twirl(rho):
    """Bilateral random-Pauli-like depolarisation to Werner form: keep only <phi+> weight."""
    F = np.real(phi_p @ rho @ phi_p); return werner(F), F
def dep2(rho, eps, q1, q2, n):
    """two-qubit depolarising channel with prob eps on qubits q1,q2."""
    paulis = [I2, X, Y, Z]; out = (1 - eps) * rho
    for a in paulis:
        for b in paulis:
            ops = [I2] * n; ops[q1] = a; ops[q2] = b; U = kron(*ops)
            out = out + eps / 16 * U @ rho @ U.conj().T
    return out

def bbpssw_dm(F, eps=0.0):
    """One round, exact DM. qubits: A1 B1 A2 B2. Bilateral CNOTs with optional
    two-qubit depolarising noise eps after each (on A1A2 and on B1B2)."""
    n = 4; rho = np.kron(werner(F), werner(F))
    for (c, t) in [(0, 2), (1, 3)]:
        U = cnot(c, t, n); rho = U @ rho @ U.conj().T
        if eps > 0: rho = dep2(rho, eps, c, t, n)
    keep = kron(I2, I2, P0, P0) + kron(I2, I2, P1, P1)
    rho = keep @ rho @ keep; p = np.real(np.trace(rho)); rho /= p
    r1 = ptrace_keep(rho, [0, 1], n)
    return np.real(phi_p @ r1 @ phi_p), p

def swap_dm(F1, F2):
    """Entanglement swap: qubits A B1 B2 C; pairs (A,B1) (B2,C); BSM on B1B2 with
    Pauli correction on C. Returns fidelity of (A,C) with phi+ averaged over outcomes."""
    n = 4; rho = np.kron(werner(F1), werner(F2)); F_tot = 0.0
    corr = {0: I2, 1: X @ Z, 2: X, 3: Z}   # corrections mapping each BSM outcome to phi+
    for k, b in enumerate(BELL):
        Pb = kron(I2, proj(b), I2)
        r = Pb @ rho @ Pb; p = np.real(np.trace(r))
        rAC = ptrace_keep(r / p, [0, 3], n)
        # fixed (standard) Pauli correction for this BSM outcome, applied on C
        P = corr[k]
        F_tot += p * np.real(phi_p @ (np.kron(I2, P) @ rAC @ np.kron(I2, P).conj().T) @ phi_p)
    return F_tot

out = {}
# 1. BBPSSW recurrence
Fs = [0.51, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.9194, 0.95, 0.98]
rows = []
for F in Fs:
    fd, pd = bbpssw_dm(F); fa, pa = bbpssw_round(F)
    e = (1 - F) / 3; pv2 = F*F + (2/3)*F*(1-F) + (1/3)*(1-F)**2; fv2 = (F*F + (1/3)*(1-F)**2) / pv2
    rows.append(dict(F_in=F, F_dm=fd, P_dm=pd, F_model=fa, P_model=pa, F_v2=fv2, err_model=fa - fd, err_v2=fv2 - fd))
out["bbpssw"] = rows
print("BBPSSW: max |model - exact DM| =", max(abs(r["err_model"]) for r in rows),
      " max (naive recurrence - exact DM) =", max(r["err_v2"] for r in rows))
# 2. Werner swap composition
rows = []
for F1, F2 in [(0.95, 0.95), (0.9716, 0.9716), (0.9, 0.8), (0.7, 0.99), (0.55, 0.6)]:
    fd = swap_dm(F1, F2); w = ((4*F1-1)/3) * ((4*F2-1)/3); fm = (1 + 3*w) / 4
    rows.append(dict(F1=F1, F2=F2, F_dm=fd, F_werner=fm, F_product=F1*F2, err=fm - fd))
out["swap"] = rows
print("Swap: max |Werner composition - exact DM| =", max(abs(r["err"]) for r in rows),
      "; product rule error up to", max(abs(r["F_product"] - r["F_dm"]) for r in rows))
# 3. gate-noise sensitivity of 3-round purification of the clean cardinal link (p = 5%)
F_clean = Physics(noise=0.05).clean_F(1.0)
rows = []
for eps in [0.0, 0.001, 0.005, 0.01, 0.02]:
    F = F_clean; hist = [F]
    for r in range(4):
        F, _ = bbpssw_dm(F, eps); hist.append(F)
    rows.append(dict(eps=eps, F_rounds=hist))
out["gate_noise"] = rows
for r in rows: print("eps=%.3f" % r["eps"], " ".join("%.4f" % f for f in r["F_rounds"]))
# 3b. the simulator's gate-noisy round (qunet_tqe.noisy_purify_round, a separate
#     implementation) against this script's density-matrix round
err = 0.0
for eps in [0.001, 0.002, 0.005, 0.01, 0.02]:
    for F in [0.6, 0.7, 0.8, 0.9, 0.95, 0.98]:
        err = max(err, abs(noisy_purify_round(F, eps) - bbpssw_dm(F, eps)[0]))
out["gate_noise_sim_vs_dm"] = err
print("gate-noisy round: max |simulator - DM| =", err)

# 5. memory channels (Physics.decay) against density-matrix evolution
def depol1(rho, e, q, n):
    """single-qubit depolarising on qubit q: rho -> e rho + (1-e) I/2 (x) Tr_q rho"""
    out = e * rho
    for P in [I2, X, Y, Z]:
        ops = [I2] * n; ops[q] = P; U = kron(*ops)
        out = out + (1 - e) / 4 * U @ rho @ U.conj().T
    return out
def deph1(rho, e, q, n):
    ops = [I2] * n; ops[q] = Z; U = kron(*ops)
    return (1 + e) / 2 * rho + (1 - e) / 2 * U @ rho @ U.conj().T
mem = {}
for name, chan in [("depol2", depol1), ("deph2", deph1)]:
    err = 0.0
    for F in [0.6, 0.8, 0.9, 0.97]:
        for t in [0.005, 0.02, 0.1]:
            T2 = 0.1; e = np.exp(-t / T2)
            rho = chan(chan(werner(F), e, 0, 2), e, 1, 2)
            F_dm = np.real(phi_p @ rho @ phi_p)
            F_model = Physics(T2=T2, memory=name).decay(F, t)
            err = max(err, abs(F_model - F_dm))
    mem[name] = err
# 'half' model: exact for one dephasing qubit on |phi+>; deviation for Werner inputs
dev = 0.0; err_pure = 0.0
for F in [0.6, 0.8, 0.9, 0.97, 1.0]:
    for t in [0.005, 0.02, 0.1]:
        e = np.exp(-t / 0.1)
        F_dm = np.real(phi_p @ deph1(werner(F), e, 0, 2) @ phi_p)
        F_model = Physics(T2=0.1, memory="half").decay(F, t)
        if F == 1.0:
            err_pure = max(err_pure, abs(F_model - F_dm))
        dev = max(dev, F_model - F_dm)
mem["half_pure_phi_plus"] = err_pure
mem["half_minus_onequbit_dephasing_max"] = dev
out["memory"] = mem
print("memory channels vs DM:", mem)
# 4. resource cost per purified link
rows = []
for d in [1.0, np.sqrt(2)]:
    F0 = Physics(noise=0.05).clean_F(d)
    for r in range(5):
        n_pairs, Fo = purify_cost(F0, r)
        rows.append(dict(d_km=d, rounds=r, F_out=Fo, raw_pairs=n_pairs))
out["cost"] = rows
for r in rows: print("d=%.3f r=%d F=%.4f pairs=%.2f" % (r["d_km"], r["rounds"], r["F_out"], r["raw_pairs"]))
os.makedirs("results_tqe", exist_ok=True)
json.dump(out, open("results_tqe/physics_validation.json", "w"), indent=2)
