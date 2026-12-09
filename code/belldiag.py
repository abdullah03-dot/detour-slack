"""belldiag.py -- Bell-diagonal link algebra: DEJMPS in closed form.

A Bell-diagonal two-qubit state is described by its weights on the Bell basis,
in the DEJMPS order  v = (A, B, C, D) = (Phi+, Psi-, Psi+, Phi-),  or equivalently
by its three Pauli correlations in the Phi+ frame,

    c = (<XX>, -<YY>, <ZZ>) = (A - B + C - D,  A + B - C - D,  A - B - C + D),

so that the fidelity with Phi+ is  F = A = (1 + c_x + c_y + c_z) / 4.  A Werner
state of fidelity F has c = (w, w, w) with w = (4F - 1)/3.

Every channel in the paper's model acts diagonally in these coordinates:
  * entanglement swapping (ideal Bell measurement and Pauli correction to Phi+)
    multiplies the correlations of the two pairs componentwise, and the swap
    imperfection (two-qubit depolarizing, parameter lambda_s) multiplies all three
    by lambda_s;  for Werner pairs this is w = lambda_s w1 w2, eq. (3) of the paper;
  * per-qubit depolarizing memories ("depol2") multiply all three by e^{-2t/T2};
  * per-qubit dephasing memories ("deph2") multiply c_x and c_y by e^{-2t/T2};
  * the baseline map ("half") replaces the state by Werner(1/2) with probability
    1 - e^{-t/T2}:  c -> e c + (1 - e)/3.
Hence along a path of h links the delivered correlations are
    c_j = decay( lambda_s^(h-1) * prod_i c_{i,j} ),      j = x, y, z,
the vector version of the Werner composition. DEJMPS maps Bell-diagonal states
to Bell-diagonal states (Deutsch et al., PRL 77, 2818 (1996)):
    N  = (A + B)^2 + (C + D)^2           (success probability)
    A' = (A^2 + B^2)/N,  B' = 2CD/N,  C' = (C^2 + D^2)/N,  D' = 2AB/N.
BBPSSW (with twirl) is the special case in which the state is re-twirled to
Werner form after every round.

Rules shared with qunet_tqe.py: a link whose raw fidelity is at most 1/2 is not
purified; the expected number of raw pairs per purified pair is N_r = 2 N_{r-1}/P_r.
The module is used for the DEJMPS closed form, the DEJMPS design chart and the
DEJMPS Monte Carlo study (E15). It is checked against the discrete-event,
density-matrix simulation (des_validation, block PF) path by path.
"""
from __future__ import annotations

import math
from typing import Sequence, Tuple

Vec = Tuple[float, float, float, float]
Corr = Tuple[float, float, float]


def werner_vec(F: float) -> Vec:
    e = (1.0 - F) / 3.0
    return (F, e, e, e)


def corr(v: Vec) -> Corr:
    A, B, C, D = v
    return (A - B + C - D, A + B - C - D, A - B - C + D)


def vec(c: Corr) -> Vec:
    cx, cy, cz = c
    return ((1 + cx + cy + cz) / 4, (1 - cx + cy - cz) / 4, (1 + cx - cy - cz) / 4, (1 - cx - cy + cz) / 4)


def fid(c: Corr) -> float:
    return (1.0 + c[0] + c[1] + c[2]) / 4.0


def dejmps_round(v: Vec) -> Tuple[Vec, float]:
    A, B, C, D = v
    N = (A + B) ** 2 + (C + D) ** 2
    return ((A * A + B * B) / N, 2 * C * D / N, (C * C + D * D) / N, 2 * A * B / N), N


def bbpssw_round(v: Vec) -> Tuple[Vec, float]:
    F = v[0]
    e = (1.0 - F) / 3.0
    p = F * F + 2.0 * F * e + 5.0 * e * e
    return werner_vec((F * F + e * e) / p), p


ROUND = {"dejmps": dejmps_round, "bbpssw": bbpssw_round}


def purify(F_raw: float, rounds: int, scheme: str) -> Tuple[Vec, float]:
    """r rounds of the given protocol on a raw Werner pair. Returns the output
    Bell vector and the expected number of raw pairs consumed (nested recurrence).
    As in qunet_tqe.purify, a pair at or below F = 1/2 is not purified."""
    v, n = werner_vec(F_raw), 1.0
    for _ in range(rounds):
        if v[0] <= 0.5:
            break
        v, p = ROUND[scheme](v)
        n = 2.0 * n / p
    return v, n


def decay(c: Corr, t: float, memory: str, T2: float) -> Corr:
    if t <= 0.0:
        return c
    if memory == "half":
        e = math.exp(-t / T2)
        return tuple(e * x + (1.0 - e) / 3.0 for x in c)
    e = math.exp(-2.0 * t / T2)
    if memory == "depol2":
        return (c[0] * e, c[1] * e, c[2] * e)
    if memory == "deph2":
        return (c[0] * e, c[1] * e, c[2])
    raise ValueError(memory)


def e2e(link_corrs: Sequence[Corr], t: float, lam_swap: float, memory: str, T2: float) -> float:
    """Delivered fidelity of a path whose links have the given correlations,
    stored for time t after delivery."""
    h = len(link_corrs)
    c = [lam_swap ** (h - 1)] * 3
    for ci in link_corrs:
        c = [c[j] * ci[j] for j in range(3)]
    return fid(decay(tuple(c), t, memory, T2))
