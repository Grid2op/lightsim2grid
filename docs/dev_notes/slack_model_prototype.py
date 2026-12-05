"""
Companion of slack_handling_refactor.md: a standalone Newton written on the model of that
note, to check its claims numerically. Needs numpy, scipy and pandapower; nothing from
lightsim2grid. Run it as a script.

Three INDEPENDENT roles:
  * gauge  : angle_ref_bus, the one bus whose angle is fixed (no theta column).
  * w_i    : the bus' share of active_power_balancing (weights summing to 1). The balance
             is ONE scalar unknown alpha per island: P_i(V) - P_spec_i - w_i * alpha = 0.
  * pv_i   : |V| fixed (no Vm column, no Q row) or not. Nothing to do with the slack.

Unknowns : theta (all but gauge), Vm (non-pv), alpha          -> (n-1) + n_pq + 1
Equations: P at EVERY bus (the gauge included), Q at non-pv    ->  n    + n_pq
The textbook "slack bus" (theta, |V| fixed; P, Q free) is gauge + pv + w = e_gauge, with
the (P_gauge row, alpha column) pair eliminated: d P_gauge / d alpha = -1 is its only
entry in the alpha column, so it is a trivial 1x1 pivot.
"""
import warnings
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

warnings.filterwarnings("ignore")
import pandapower as pp
import pandapower.networks as pn


def dSbus_dV(Ybus, V):
    """polar derivatives (same as pandapower / MATPOWER)"""
    Ibus = Ybus @ V
    diagV = sp.diags(V)
    diagIbus = sp.diags(Ibus)
    diagVnorm = sp.diags(V / np.abs(V))
    dS_dVm = diagV @ np.conj(Ybus @ diagVnorm) + np.conj(diagIbus) @ diagVnorm
    dS_dVa = 1j * diagV @ np.conj(diagIbus - Ybus @ diagV)
    return sp.csc_matrix(dS_dVa), sp.csc_matrix(dS_dVm)


def solve(Ybus, Sspec, V0, gauge, pv, w, tol=1e-10, max_iter=20, verbose=False):
    """Newton on the decomposed formulation. pv: bool mask, w: weights (sum 1)."""
    n = Ybus.shape[0]
    w = np.asarray(w, float)
    th_bus = np.array([b for b in range(n) if b != gauge])      # theta columns
    vm_bus = np.flatnonzero(~pv)                                  # Vm columns, Q rows
    p_bus = np.arange(n)                                          # P rows: all buses
    nth, nvm = len(th_bus), len(vm_bus)
    V = V0.astype(complex).copy()
    alpha = 0.0
    J = None
    for it in range(max_iter + 1):
        mis = V * np.conj(Ybus @ V) - Sspec
        F = np.r_[mis.real[p_bus] - w[p_bus] * alpha, mis.imag[vm_bus]]
        if np.max(np.abs(F)) < tol:
            return V, alpha, it, J
        dVa, dVm = dSbus_dV(Ybus, V)
        J = sp.bmat([
            [dVa.real[p_bus][:, th_bus], dVm.real[p_bus][:, vm_bus], sp.csc_matrix(-w[p_bus][:, None])],
            [dVa.imag[vm_bus][:, th_bus], dVm.imag[vm_bus][:, vm_bus], None],
        ], format="csc")
        dx = spla.spsolve(J, -F)
        Va, Vm = np.angle(V), np.abs(V)
        Va[th_bus] += dx[:nth]
        Vm[vm_bus] += dx[nth:nth + nvm]
        alpha += dx[-1]
        V = Vm * np.exp(1j * Va)
    raise RuntimeError(f"did not converge, |F|={np.max(np.abs(F)):.2e}")


def pattern(J):
    J = sp.csc_matrix(J)
    J.data[:] = 1
    return J


# ---------------------------------------------------------------------- the grid
net = pn.case14()
pp.runpp(net, init="flat")
ppc = net._ppc
Ybus = ppc["internal"]["Ybus"].tocsc()
bus = ppc["internal"]["bus"]
gen = ppc["internal"]["gen"]
baseMVA = ppc["baseMVA"]
n = Ybus.shape[0]
# Sspec: generators (their set-points) minus loads, in pu. The ext_grid's P is a
# set-point too, here 0: what it takes is alpha's business.
from pandapower.pypower.idx_bus import PD, QD, BUS_TYPE, REF
from pandapower.pypower.idx_gen import GEN_BUS, PG, VG
Sload = (bus[:, PD] + 1j * bus[:, QD]) / baseMVA
Sgen = np.zeros(n, complex)
ref_pp = int(np.flatnonzero(bus[:, BUS_TYPE] == REF)[0])
for g in gen:
    b = int(g[GEN_BUS])
    if b != ref_pp:
        Sgen[b] += g[PG] / baseMVA
Sspec = Sgen - Sload
pv0 = np.zeros(n, bool)
pv0[gen[:, GEN_BUS].astype(int)] = True
V0 = np.ones(n, complex)
V0[gen[:, GEN_BUS].astype(int)] = gen[:, VG]
V_pp = ppc["internal"]["V"]
gen_bus = sorted(set(int(b) for b in gen[:, GEN_BUS]))
load_bus = [b for b in range(n) if b not in gen_bus]


def e(k):
    x = np.zeros(n)
    x[k] = 1.0
    return x


def shift(V, b):
    """the same state, angles measured from bus b"""
    return V * np.exp(-1j * np.angle(V[b]))


print(f"case14: n={n}, generator buses {gen_bus}, pandapower ref bus {ref_pp}\n")

# E1 ------------------------------------------------------------------------------
V1, a1, it, J1 = solve(Ybus, Sspec, V0, gauge=ref_pp, pv=pv0, w=e(ref_pp))
print("E1  textbook slack (gauge = ref, w = e_ref, ref PV)")
print(f"    |V - V_pandapower| = {np.max(np.abs(V1 - V_pp)):.1e}, it={it}, "
      f"alpha = ref P = {a1 * baseMVA:.3f} MW (pandapower {net.res_ext_grid.p_mw[0]:.3f})")

# E2 ------------------------------------------------------------------------------
g = load_bus[-1]
V2, a2, it, _ = solve(Ybus, Sspec, V0, gauge=g, pv=pv0, w=e(ref_pp))
print(f"\nE2  gauge moved to load bus {g} (PQ, nothing on it), the balance stays on bus {ref_pp}")
print(f"    same state up to the angle datum: |shift(V2) - shift(V1)| = "
      f"{np.max(np.abs(shift(V2, ref_pp) - shift(V1, ref_pp))):.1e}, it={it}")

# E3 ------------------------------------------------------------------------------
# the reference bus with theta and Q fixed (not |V|): give it the Q E1 found there
pv3 = pv0.copy()
pv3[ref_pp] = False
S3 = Sspec.copy()
S_ref = V1[ref_pp] * np.conj(Ybus[ref_pp] @ V1)[0] + Sload[ref_pp]
S3[ref_pp] += 1j * S_ref.imag
V3, a3, it, _ = solve(Ybus, S3, V0, gauge=ref_pp, pv=pv3, w=e(ref_pp))
print(f"\nE3  reference bus {ref_pp} with theta and Q fixed (PQ), P free through alpha")
print(f"    |V3 - V1| = {np.max(np.abs(V3 - V1)):.1e}, it={it}: it is a well-posed problem as long "
      f"as some other bus closes the reactive balance")
try:
    pvnone = np.zeros(n, bool)
    S3b = Sspec.copy()
    for b in gen_bus:   # every bus PQ, with the Q E1 found at the generators
        S3b[b] += 1j * (V1[b] * np.conj(Ybus[b] @ V1)[0] + Sload[b]).imag
    V3b, _, it, _ = solve(Ybus, S3b, np.ones(n, complex), gauge=ref_pp, pv=pvnone, w=e(ref_pp))
    print(f"    every bus PQ (consistent Q targets): converges in {it} it, "
          f"|V-V1|={np.max(np.abs(V3b - V1)):.1e} -- consistent data, so one solution; "
          f"but nothing absorbs a reactive error any more")
except RuntimeError as exc:
    print("    every bus PQ:", exc)

# E4 ------------------------------------------------------------------------------
w4 = np.zeros(n)
w4[gen_bus] = 1.0
w4[load_bus[3]] = 2.0   # a load bus takes a share, and stays PQ
w4 /= w4.sum()
V4, a4, it, _ = solve(Ybus, Sspec, V0, gauge=ref_pp, pv=pv0, w=w4)
P4 = (V4 * np.conj(Ybus @ V4)).real - (Sspec.real + w4 * a4)
print(f"\nE4  distributed slack over the generators AND load bus {load_bus[3]} (PQ), it={it}")
print(f"    alpha = {a4 * baseMVA:.3f} MW, load bus share = {w4[load_bus[3]] * a4 * baseMVA:.3f} MW, "
      f"max P residual {np.max(np.abs(P4)):.1e}")
for gb in (ref_pp, g):
    V4g, a4g, _, _ = solve(Ybus, Sspec, V0, gauge=gb, pv=pv0, w=w4)
    print(f"    gauge on bus {gb:2d}: alpha = {a4g * baseMVA:.6f} MW, "
          f"|shift(V) - shift(V4)| = {np.max(np.abs(shift(V4g, 0) - shift(V4, 0))):.1e}")

# E5 ------------------------------------------------------------------------------
# a batch of contingencies: each generator tripped in turn, the reference's included.
# The gauge never moves. A row changes only VALUES: w (renormalised) and the PV
# pinning of the tripped unit's bus (identity on its Q row, as set_pv_pinned_buses).
print("\nE5  every generator tripped in turn, gauge fixed on bus", ref_pp)
w_base = np.zeros(n)
w_base[gen_bus] = 1.0
w_base /= w_base.sum()
# the pattern reserved up front: Vm column + Q row at every generator bus (switchable),
# alpha entries at every bus that may carry weight


def solve_pinned(Sspec, V0, gauge, pinned, w, tol=1e-10, max_iter=20):
    """same as solve, but PV is a VALUE: a pinned bus' Q row reads dVm = 0 (identity)."""
    n = Ybus.shape[0]
    th_bus = np.array([b for b in range(n) if b != gauge])
    nth = len(th_bus)
    V = V0.astype(complex).copy()
    alpha = 0.0
    J = None
    w_pat = np.where(w_base > 0, 1.0, 0.0)  # the alpha entries reserved
    for it in range(max_iter + 1):
        mis = V * np.conj(Ybus @ V) - Sspec
        Fq = np.where(pinned, 0.0, mis.imag)
        F = np.r_[mis.real - w * alpha, Fq]
        if np.max(np.abs(F)) < tol:
            return V, alpha, it, J
        dVa, dVm = dSbus_dV(Ybus, V)
        Qva = sp.diags(np.where(pinned, 0.0, 1.0)) @ dVa.imag[:, th_bus]
        Qvm = sp.diags(np.where(pinned, 0.0, 1.0)) @ dVm.imag + sp.diags(np.where(pinned, 1.0, 0.0))
        acol = sp.csc_matrix(-np.where(w_pat > 0, w, 0.0)[:, None])
        J = sp.bmat([[dVa.real[:, th_bus], dVm.real, acol], [Qva, Qvm, None]], format="csc")
        dx = spla.spsolve(J, -F)
        Va, Vm = np.angle(V), np.abs(V)
        Va[th_bus] += dx[:nth]
        Vm += dx[nth:nth + n]
        alpha += dx[-1]
        V = Vm * np.exp(1j * Va)
    raise RuntimeError("no convergence")


row_patterns = []
for tripped in gen_bus:
    S5 = Sspec.copy()
    S5[tripped] -= Sgen[tripped]          # its set-point leaves the balance
    w5 = w_base.copy()
    w5[tripped] = 0.0
    w5 /= w5.sum()
    pinned = pv0.copy()
    pinned[tripped] = False                # the bus loses its voltage pinning
    V5, a5, it, J5 = solve_pinned(S5, V0, ref_pp, pinned, w5)
    # the structural pattern (every reserved slot, zero or not) never changes
    row_patterns.append(pattern(J5))
    # check against a one-off solve built from scratch, with its own layout
    V5b, a5b, _, _ = solve(Ybus, S5, V0, gauge=ref_pp, pv=pinned, w=w5)
    tag = " <- the reference's own unit" if tripped == ref_pp else ""
    print(f"    trip gen on bus {tripped:2d}: it={it}, alpha={a5 * baseMVA:7.3f} MW, "
          f"|V - one-off| = {np.max(np.abs(V5 - V5b)):.1e}{tag}")
union = row_patterns[0]
for P in row_patterns[1:]:
    union = union.maximum(P)
inside = all((P - P.multiply(union)).nnz == 0 for P in row_patterns)
print(f"    one {union.shape} pattern with {union.nnz} slots holds every row's J: {inside} "
      f"(rows use {min(P.nnz for P in row_patterns)}..{max(P.nnz for P in row_patterns)} of them)")
