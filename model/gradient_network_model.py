"""
Christmas-tree microfluidic gradient generator: resistance-network model.

Nodes N(s, j): stage s = 0..S, j = 0..s+1  (stage S holds the S+2 outlets).
Each node at stage s < S feeds two branches: "left" to N(s+1, j) and
"right" to N(s+1, j+1). Every downstream node mixes its incoming streams
perfectly (flow-weighted), which is what the serpentine mixers are for.

Hydraulics: every channel is a rectangle (width w, depth h, length L) with
resistance R = dP / Q. Kirchhoff nodal analysis gives pressures and flows.

Usage:  python3 gradient_network_model.py
"""
import math
import numpy as np
from scipy.optimize import least_squares

MU = 1.003e-3  # Pa*s, water at 20 C (matches the 0.01003 poise in CFD)


def channel_resistance(w, h, L, mu=MU):
    """Exact rectangular-duct resistance (series solution), Pa*s/m^3.
    w, h, L in metres. Works for any aspect ratio (uses the shorter side as h)."""
    a, b = max(w, h), min(w, h)  # b is the short side
    s = 0.0
    for n in range(1, 400, 2):
        s += math.tanh(n * math.pi * a / (2 * b)) / n**5
    return 12 * mu * L / (a * b**3 * (1 - 192 * b / (math.pi**5 * a) * s))


def build_edges(S):
    """Return list of (from_node, to_node) with nodes as (s, j) tuples."""
    edges = []
    for s in range(S):
        for j in range(s + 2):
            edges.append(((s, j), (s + 1, j)))        # left branch
            edges.append(((s, j), (s + 1, j + 1)))    # right branch
    return edges


def solve(S, widths, h, L, Q_in, R_out=0.0):
    """widths: array, one per edge (metres). R_out: series resistance of each
    outlet stub (Pa*s/m^3). Returns dict of results."""
    edges = build_edges(S)
    R = np.array([channel_resistance(w, h, L) for w in widths])
    nodes = [(s, j) for s in range(S + 1) for j in range(s + 2)]
    idx = {n: i for i, n in enumerate(nodes)}
    n_nodes = len(nodes)
    G = np.zeros((n_nodes, n_nodes))
    for (a, b), r in zip(edges, R):
        ia, ib = idx[a], idx[b]
        g = 1.0 / r
        G[ia, ia] += g; G[ib, ib] += g
        G[ia, ib] -= g; G[ib, ia] -= g
    rhs = np.zeros(n_nodes)
    for j in (0, 1):                       # two inlets inject Q_in each
        rhs[idx[(0, j)]] = Q_in
    if R_out > 0:                          # outlet stubs: each outlet node -> ground
        for j in range(S + 2):
            i = idx[(S, j)]
            G[i, i] += 1.0 / R_out
        free = list(range(n_nodes))
    else:                                  # outlets held at P = 0
        fixed = [idx[(S, j)] for j in range(S + 2)]
        free = [i for i in range(n_nodes) if i not in fixed]
    P = np.zeros(n_nodes)
    P[free] = np.linalg.solve(G[np.ix_(free, free)], rhs[free])
    q = np.array([(P[idx[a]] - P[idx[b]]) / r for (a, b), r in zip(edges, R)])
    # concentration: stage 0 inlets are 0 and 1; downstream = flow-weighted mix
    c = {(0, 0): 0.0, (0, 1): 1.0}
    for s in range(1, S + 1):
        for j in range(s + 2):
            qin = 0.0; cq = 0.0
            for (a, b), qe in zip(edges, q):
                if b == (s, j):
                    qin += qe; cq += qe * c[a]
            c[(s, j)] = cq / qin
    outlet_c = np.array([c[(S, j)] for j in range(S + 2)])
    outlet_q = np.zeros(S + 2)
    for (a, b), qe in zip(edges, q):
        if b[0] == S:
            outlet_q[b[1]] += qe
    return dict(R=R, q=q, P=P[idx[(0, 0)]], P_in=(P[idx[(0, 0)]], P[idx[(0, 1)]]),
                outlet_c=outlet_c, outlet_q=outlet_q, edges=edges)


def mirror_map(S):
    """For each edge index, the index of its mirror-image edge (j -> s+1-j)."""
    edges = build_edges(S)
    pos = {e: i for i, e in enumerate(edges)}
    m = []
    for (a, b) in edges:
        s, j = a
        # mirror node j -> (s+1) - j ; left<->right swap
        a2 = (s, (s + 1) - j)
        # branch target j' = j or j+1 ; mirror target index = (s+2) - j'
        b2 = (b[0], (b[0] + 1) - b[1])
        m.append(pos[(a2, b2)])
    return m


def optimise(S, h, L, Q_in, w0, w_min, w_max):
    m = mirror_map(S)
    # unique edge groups under mirror symmetry
    groups, seen = [], set()
    for i, mi in enumerate(m):
        if i in seen:
            continue
        g = sorted({i, mi}); groups.append(g); seen.update(g)
    target = np.linspace(0.0, 1.0, S + 2)

    def widths_from(x):
        w = np.empty(len(m))
        for gval, g in zip(x, groups):
            for i in g:
                w[i] = gval
        return w

    def resid(x):
        r = solve(S, widths_from(x * 1e-6), h, L, Q_in)
        return r["outlet_c"] - target

    x0 = np.full(len(groups), w0 * 1e6)
    res = least_squares(resid, x0, bounds=(w_min * 1e6, w_max * 1e6))
    return widths_from(res.x * 1e-6), groups, res


if __name__ == "__main__":
    from scipy.optimize import minimize

    # ---- geometry that will be drawn in Fusion (all lengths in metres) ----
    S = 3                         # stages -> S + 2 = 5 outlets
    h = 100e-6                    # channel depth (same everywhere)
    dx, pitch = 1.2e-3, 1.0e-3    # stage spacing, node spacing within a stage
    L = math.hypot(dx, pitch / 2) # diagonal edge length = 1.300 mm
    L_stub = 0.5e-3               # outlet stub length
    w_ref = 100e-6                # reference width
    U = 0.05e-3                   # mean velocity in a 100x100 um inlet channel
    Q_in = U * w_ref * h          # flow per inlet

    edges = build_edges(S)
    stage = np.array([a[0] for a, b in edges])
    R_out = channel_resistance(w_ref, h, L_stub)

    def run(w_stage_um):
        w = np.array([w_stage_um[s] * 1e-6 for s in stage])
        return solve(S, w, h, L, Q_in, R_out)

    def report(label, w_um):
        r = run(w_um)
        print(f"{label}: widths (um) = {np.round(w_um, 3)}")
        print("   outlet c      :", np.round(r["outlet_c"], 3))
        print("   outlet Q share:", np.round(r["outlet_q"] / r["outlet_q"].sum(), 3))
        print(f"   inlet pressure: {r['P_in'][0]:.3f} Pa")
        return r

    report("EQUAL WIDTHS", [100, 100, 100])

    # one width per stage, smallest change from 100 um that makes c1 = 0.25
    con = {"type": "eq", "fun": lambda x: run(x)["outlet_c"][1] - 0.25}
    opt = minimize(lambda x: np.sum((x - 100) ** 2), [100.0] * 3,
                   constraints=[con], bounds=[(40, 250)] * 3, method="SLSQP")
    report("OPTIMISED (one width per stage)", opt.x)

    print("\nSensitivity of outlet 1 concentration (target 0.250) to width error:")
    for s in range(3):
        for d in (-1.0, +1.0):
            x = opt.x.copy(); x[s] += d
            c1 = run(x)["outlet_c"][1]
            print(f"   stage {s + 1} width {d:+.0f} um -> c1 = {c1:.3f}")
