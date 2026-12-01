"""
Partial-mixing extension of the gradient-network model.

gradient_network_model.py assumes every junction mixes its incoming streams
perfectly. CFD showed the real junctions mix about 92-93% of the way, so this
script adds one parameter, eta, and re-optimises the three stage widths.

At a junction with two incoming streams (a = lower parent, b = upper parent),
the lower outgoing channel carries
    c_L = (1 - eta) * c_a + eta * c_mix
and the upper one carries
    c_R = (1 - eta) * c_b + eta * c_mix
(eta = 1: perfect mixing, eta = 0: streams pass straight through). A common
offset keeps the total solute flux conserved.

Usage:  python3 partial_mixing_calibration.py
"""
import math
import numpy as np
from scipy.optimize import brentq, minimize

import gradient_network_model as gnm

S = 3                                   # stages -> 5 outlets
H = 100e-6                              # channel depth, m
L_DIAG = math.hypot(1.2e-3, 0.5e-3)     # diagonal edge length, m
L_STUB = 0.5e-3                         # outlet stub length, m
Q_IN = 4.89469e-13                      # per-inlet flow from CFD, m^3/s
EDGES = gnm.build_edges(S)
STAGE = [a[0] for a, b in EDGES]
R_OUT = gnm.channel_resistance(100e-6, H, L_STUB)
TARGET = np.array([0.0, 0.25, 0.5, 0.75, 1.0])


def outlets(widths_um, eta):
    """Outlet concentrations and flow shares for one width per stage (um)."""
    w = np.array([widths_um[s] * 1e-6 for s in STAGE])
    r = gnm.solve(S, w, H, L_DIAG, Q_IN, R_OUT)
    q = dict(zip(EDGES, r["q"]))
    ce = {}                                           # concentration on each edge
    for s in range(S):
        for j in range(s + 2):
            a, left, right = (s, j), (s + 1, j), (s + 1, j + 1)
            if s == 0:
                ce[(a, left)] = ce[(a, right)] = {(0, 0): 0.0, (0, 1): 1.0}[a]
                continue
            ins = []
            if j >= 1:
                ins.append(((s - 1, j - 1), a))       # lower parent
            if j <= s:
                ins.append(((s - 1, j), a))           # upper parent
            qs = [q[e] for e in ins]
            cs = [ce[e] for e in ins]
            c_mix = sum(x * y for x, y in zip(qs, cs)) / sum(qs)
            if len(ins) == 1:
                ce[(a, left)] = ce[(a, right)] = c_mix
                continue
            c_l = (1 - eta) * cs[0] + eta * c_mix
            c_r = (1 - eta) * cs[1] + eta * c_mix
            q_l, q_r = q[(a, left)], q[(a, right)]
            off = (sum(qs) * c_mix - q_l * c_l - q_r * c_r) / (q_l + q_r)
            ce[(a, left)], ce[(a, right)] = c_l + off, c_r + off
    c_out = []
    for j in range(S + 2):
        ins = [e for e in EDGES if e[1] == (S, j)]
        c_out.append(sum(q[e] * ce[e] for e in ins) / sum(q[e] for e in ins))
    return np.array(c_out), r["outlet_q"] / r["outlet_q"].sum()


if __name__ == "__main__":
    first_widths = [80.490, 107.977, 114.363]     # first design (perfect-mixing optimum)
    cfd_first_c1 = (0.221565 + (1 - 0.776288)) / 2    # symmetrised CFD value at outlet 2

    eta_fit = brentq(lambda e: outlets(first_widths, e)[0][1] - cfd_first_c1, 0.5, 1.0)
    print(f"eta fitted to the first CFD run (unrounded CFD values): {eta_fit:.3f}")
    # The built design used eta = 0.931, fitted to the CFD outlet value rounded
    # to 0.222; the two differ by 0.001 and change the widths slightly.
    eta = 0.931

    # one width per stage, as close to 100 um as possible, outlet 2 = 0.250,
    # stage widths no smaller than 80 um (keeps >= 4 mesh cells across at 20 um)
    con = {"type": "eq", "fun": lambda x: outlets(x, eta)[0][1] - 0.25}
    opt = minimize(lambda x: np.sum((x - 100) ** 2), [90, 105, 115],
                   constraints=[con], bounds=[(80, 250)] * 3, method="SLSQP")
    c, shares = outlets(opt.x, eta)
    print("recalibrated widths (um):", np.round(opt.x, 3))
    print("predicted outlets       :", np.round(c, 3))
    print("predicted flow shares   :", np.round(shares, 3))
    print("target                  :", TARGET)
