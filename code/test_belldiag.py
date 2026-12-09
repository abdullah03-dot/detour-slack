"""test_belldiag.py -- exact density-matrix checks of belldiag.py.

1. DEJMPS round (rotations, bilateral CNOT, coincidence) vs the closed-form update,
   on random Bell-diagonal inputs, including the success probability.
2. Entanglement swapping of two Bell-diagonal pairs (Bell measurement on the middle
   qubits, Pauli correction to the Phi+ frame, averaged over outcomes) multiplies the
   correlations componentwise; with a two-qubit depolarizing swap error of
   parameter lambda the result is scaled by lambda.
3. The memory maps: per-qubit depolarizing and dephasing on both qubits, and the
   baseline replacement channel, act on the correlations as stated.
4. Positivity used by assumption (A): r <= 6 rounds of either protocol on a Werner
   input with F >= 1/4 give nonnegative correlations.
Run:  python test_belldiag.py   (expects "all belldiag tests passed")
"""
import math
from functools import reduce

import numpy as np

import belldiag as BD

I2 = np.eye(2)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
Y = 1j * X @ Z
s2 = np.sqrt(2)
BELL = {  # DEJMPS order: Phi+, Psi-, Psi+, Phi-
    "A": np.array([1, 0, 0, 1]) / s2, "B": np.array([0, 1, -1, 0]) / s2,
    "C": np.array([0, 1, 1, 0]) / s2, "D": np.array([1, 0, 0, -1]) / s2}
ORDER = "ABCD"
kr = lambda *o: reduce(np.kron, o)


def rho_of(v):
    return sum(v[i] * np.outer(BELL[k], BELL[k].conj()) for i, k in enumerate(ORDER))


def vec_of(rho):
    return tuple(float(np.real(BELL[k].conj() @ rho @ BELL[k])) for k in ORDER)


def rand_vec(rng, fmin=0.55):
    while True:
        v = rng.dirichlet([1, 1, 1, 1])
        if v[0] >= fmin:
            return tuple(v)


def op(n, which):
    """n-qubit operator from a dict {qubit: 2x2}."""
    return kr(*[which.get(i, I2) for i in range(n)])


def cnot(n, c, t):
    P0, P1 = np.diag([1, 0]), np.diag([0, 1])
    return op(n, {c: P0}) + op(n, {c: P1, t: X})


def ptrace(rho, keep, n):
    rho = rho.reshape([2] * 2 * n)
    idx = list(range(n))
    out = [i for i in idx if i not in keep]
    letters = "abcdefghijklmnop"
    ins = [letters[i] for i in range(n)] + [letters[i + n] for i in range(n)]
    for i in out:
        ins[i + n] = ins[i]
    outs = [letters[i] for i in keep] + [letters[i + n] for i in keep]
    r = np.einsum("".join(ins) + "->" + "".join(outs), rho)
    d = 2 ** len(keep)
    return r.reshape(d, d)


def test_dejmps(rng):
    # qubits: 0 = A1 (Alice, kept), 1 = B1 (Bob, kept), 2 = A2 (Alice, measured), 3 = B2
    Rx = lambda th: np.cos(th / 2) * I2 - 1j * np.sin(th / 2) * X
    worst = 0.0
    for _ in range(200):
        v = rand_vec(rng)
        rho = np.kron(rho_of(v), rho_of(v))
        U = op(4, {0: Rx(np.pi / 2), 2: Rx(np.pi / 2), 1: Rx(-np.pi / 2), 3: Rx(-np.pi / 2)})
        rho = U @ rho @ U.conj().T
        C = cnot(4, 0, 2) @ cnot(4, 1, 3)
        rho = C @ rho @ C.conj().T
        P0, P1 = np.diag([1, 0]), np.diag([0, 1])
        keep = op(4, {2: P0, 3: P0}) + op(4, {2: P1, 3: P1})
        rho = keep @ rho @ keep
        p = float(np.real(np.trace(rho)))
        out = vec_of(ptrace(rho / p, [0, 1], 4))
        v2, p2 = BD.dejmps_round(v)
        worst = max(worst, abs(p - p2), *[abs(a - b) for a, b in zip(out, v2)])
    assert worst < 1e-12, worst
    return worst


def test_swap(rng):
    # qubits 0-1 pair 1, 2-3 pair 2; Bell measurement on 1, 2; correction on 3
    worst = 0.0
    for _ in range(200):
        v1, v2 = rand_vec(rng, 0.3), rand_vec(rng, 0.3)
        lam = rng.uniform(0.9, 1.0)
        rho = np.kron(rho_of(v1), rho_of(v2))
        out = np.zeros((4, 4), dtype=complex)
        corr_ops = {"A": I2, "B": X @ Z, "C": X, "D": Z}   # Pauli that maps Phi+ -> each Bell state
        for k in ORDER:
            proj = np.kron(np.kron(I2, np.outer(BELL[k], BELL[k].conj())), I2)
            r = proj @ rho @ proj
            r = ptrace(r, [0, 3], 4)
            Pc = np.kron(I2, corr_ops[k].conj().T)
            out += Pc @ r @ Pc.conj().T
        # two-qubit depolarizing swap error with parameter lambda
        out = lam * out + (1 - lam) * np.eye(4) / 4
        c_dm = BD.corr(vec_of(out))
        c1, c2 = BD.corr(v1), BD.corr(v2)
        c_cf = tuple(lam * a * b for a, b in zip(c1, c2))
        worst = max(worst, *[abs(a - b) for a, b in zip(c_dm, c_cf)])
    assert worst < 1e-12, worst
    return worst


def test_memory(rng):
    worst = 0.0
    for _ in range(100):
        v = rand_vec(rng, 0.3)
        rho = rho_of(v)
        t, T2 = rng.uniform(0, 0.3), rng.uniform(0.05, 1.0)
        q = np.exp(-t / T2)
        # per-qubit depolarizing on both qubits: rho -> q rho + (1-q) I/2 (x) Tr_1 ... per qubit
        def depol1(r, k):
            p = 1 - q
            ops = [np.eye(2), X, Y, Z]
            acc = (1 - 3 * p / 4) * r
            for P in ops[1:]:
                O = op(2, {k: P})
                acc = acc + p / 4 * O @ r @ O.conj().T
            return acc
        def deph1(r, k):
            p = (1 - q) / 2
            O = op(2, {k: Z})
            return (1 - p) * r + p * O @ r @ O.conj().T
        for mem, f in [("depol2", depol1), ("deph2", deph1)]:
            r = f(f(rho, 0), 1)
            c_dm = BD.corr(vec_of(r))
            c_cf = BD.decay(BD.corr(v), t, mem, T2)
            worst = max(worst, *[abs(a - b) for a, b in zip(c_dm, c_cf)])
        W = rho_of(BD.werner_vec(0.5))
        r = q * rho + (1 - q) * W
        c_cf = BD.decay(BD.corr(v), t, "half", T2)
        worst = max(worst, *[abs(a - b) for a, b in zip(BD.corr(vec_of(r)), c_cf)])
    assert worst < 1e-12, worst
    return worst


def test_werner_consistency():
    import qunet_tqe as q
    worst = 0.0
    for F in np.linspace(0.51, 0.99, 49):
        for r in range(0, 6):
            v, n = BD.purify(F, r, "bbpssw")
            n2, F2 = q.purify_cost(F, r)
            worst = max(worst, abs(v[0] - F2), abs(n - n2) / n2)
    assert worst < 1e-12, worst
    return worst


def test_positive():
    lo = math.inf
    for scheme in ("dejmps", "bbpssw"):
        for r in range(0, 7):
            for F in np.linspace(0.25, 1.0, 3001):
                lo = min(lo, min(BD.corr(BD.purify(float(F), r, scheme)[0])))
    assert lo >= -1e-12, lo
    return lo


if __name__ == "__main__":
    rng = np.random.default_rng(20261019)
    print(f"DEJMPS round vs density matrix: max err {test_dejmps(rng):.1e}")
    print(f"swap = componentwise product (x lambda): max err {test_swap(rng):.1e}")
    print(f"memory maps on correlations: max err {test_memory(rng):.1e}")
    print(f"Werner case = qunet_tqe BBPSSW recurrence and pair cost: max err {test_werner_consistency():.1e}")
    print(f"purified correlations, F >= 1/4, r <= 6: min component {test_positive():.1e} (>= 0)")
    print("all belldiag tests passed")
