"""AC optimal power flow for PEG-1354 (CasADi + Ipopt), polar formulation, MATPOWER branch model.

Network data: MATPOWER case1354pegase (R, X, B, taps, phase shifts, bus shunts, V limits, Q limits).
Operating point of the paper: loads = UC.jl level (P = UC.jl load, Q = Qd * P/Pd; negative loads 0),
units 0 <= P <= gmax (UC.jl), all units available for Q support, capacitive bus shunts scaled,
branch MVA limits = adjusted rateA (unrated: no limit).

Modes
  feasibility (default): minimize total generation (= losses) with all demand served
  --shed            : loads curtailable (P and Q in proportion); minimize generation + 1000 * shed
  --matpower        : original case (MATPOWER loads, Pmin/Pmax, gencost, rateA); for validation
Options: --out_branch k (1-based) removes one branch; --condenser bus:MVAr,... adds reactive support.
"""
import argparse, json, sys, time
import numpy as np, pandas as pd, casadi as ca
import os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from load_case import load_m

DATA = os.path.join(HERE, '..', '..', 'matpower', 'case1354pegase')


def build_and_solve(out_branches=(), shed=False, matpower=False, shunt_scale=0.3, condensers=(),
                    on_bus=None, on_br=None, verbose=0, x0=None, rate_over=(), vmargin=0.0):
    m = load_m(os.path.join(HERE, 'case1354pegase.m'))
    BUS, GEN, BR, GC = m['bus'], m['gen'], m['branch'], m['gencost']
    base = 100.0
    nb, nl, ng = len(BUS), len(BR), len(GEN)
    busnum = BUS[:, 0].astype(int); bidx = {b: k for k, b in enumerate(busnum)}
    f = np.array([bidx[int(b)] for b in BR[:, 0]]); t = np.array([bidx[int(b)] for b in BR[:, 1]])
    gb = np.array([bidx[int(b)] for b in GEN[:, 0]])
    ref = int(np.where(BUS[:, 1] == 3)[0][0])
    if on_bus is None: on_bus = np.ones(nb, bool)
    if on_br is None: on_br = np.ones(nl, bool)
    active = on_br.copy()
    for k in out_branches: active[k - 1] = False
    if matpower:
        Pd, Qd = BUS[:, 2].copy(), BUS[:, 3].copy()
        pmin, pmax = GEN[:, 9].copy(), GEN[:, 8].copy()
        rate = BR[:, 5].copy(); rated = rate > 0
        Bs = BUS[:, 5].copy()
    else:
        nodes = pd.read_csv('%s/nodes_1354.csv' % DATA)
        d = nodes['Load'].values.astype(float); P0 = BUS[:, 2]
        sc = np.where(P0 > 0, d / np.where(P0 > 0, P0, 1), 0.0)
        Pd = np.where(on_bus, d, 0.0); Qd = np.where(on_bus, BUS[:, 3] * sc, 0.0)
        pmin = np.zeros(ng); pmax = nodes['max_generation'].values.astype(float)[gb]
        lines = pd.read_csv('%s/lines_1354.csv' % DATA)
        lim = pd.read_csv('%s/limits_1354_adjusted.csv' % DATA).set_index('Line')
        rate = lines['Line'].map(lim['Normal Flow Limit (MW)']).values.astype(float)
        for k, v in rate_over: rate[int(k) - 1] = float(v)
        rated = rate < 99998
        Bs = np.where(BUS[:, 5] > 0, BUS[:, 5] * shunt_scale, BUS[:, 5])
    Gs = BUS[:, 4]
    qmin = np.where(np.isfinite(GEN[:, 4]), GEN[:, 4], -1e5); qmax = np.where(np.isfinite(GEN[:, 3]), GEN[:, 3], 1e5)
    vmin, vmax = BUS[:, 12].copy() + vmargin, BUS[:, 11].copy() - vmargin
    gon = on_bus[gb]
    # condensers: extra units with P = 0
    cb, cq = [], []
    for c in condensers:
        b, q = c; cb.append(bidx[int(b)]); cq.append(float(q))
    gb_all = np.concatenate([gb, np.array(cb, int)]); ngt = len(gb_all)
    pmin_a = np.concatenate([pmin, np.zeros(len(cb))]); pmax_a = np.concatenate([pmax, np.zeros(len(cb))])
    qmin_a = np.concatenate([qmin, -np.array(cq)]); qmax_a = np.concatenate([qmax, np.array(cq)])
    uon = np.concatenate([gon, np.ones(len(cb), bool)])
    # branch admittances
    r, x, bc = BR[:, 2], BR[:, 3], BR[:, 4]
    tap = np.where(BR[:, 8] == 0, 1.0, BR[:, 8]); sh = np.deg2rad(BR[:, 9])
    ys = 1.0 / (r + 1j * x)
    tc = tap * np.exp(1j * sh)
    Ytt = ys + 1j * bc / 2; Yff = Ytt / (tap ** 2); Yft = -ys / np.conj(tc); Ytf = -ys / tc
    A = np.where(active)[0]
    # variables
    V = ca.SX.sym('V', nb); th = ca.SX.sym('th', nb); Pg = ca.SX.sym('Pg', ngt); Qg = ca.SX.sym('Qg', ngt)
    vars_ = [V, th, Pg, Qg]
    S = ca.SX.sym('S', nb) if shed else None
    if shed: vars_.append(S)
    Vf, Vt = V[f[A]], V[t[A]]; dth = th[f[A]] - th[t[A]]
    c, s = ca.cos(dth), ca.sin(dth)
    g_ff, b_ff = Yff.real[A], Yff.imag[A]; g_ft, b_ft = Yft.real[A], Yft.imag[A]
    g_tt, b_tt = Ytt.real[A], Ytt.imag[A]; g_tf, b_tf = Ytf.real[A], Ytf.imag[A]
    Pf = g_ff * Vf ** 2 + Vf * Vt * (g_ft * c + b_ft * s)
    Qf = -b_ff * Vf ** 2 + Vf * Vt * (g_ft * s - b_ft * c)
    Pt = g_tt * Vt ** 2 + Vt * Vf * (g_tf * c - b_tf * s)
    Qt = -b_tt * Vt ** 2 + Vt * Vf * (-g_tf * s - b_tf * c)
    import scipy.sparse as sp
    nA = len(A)
    Cf = sp.csr_matrix((np.ones(nA), (f[A], np.arange(nA))), shape=(nb, nA))
    Ct = sp.csr_matrix((np.ones(nA), (t[A], np.arange(nA))), shape=(nb, nA))
    Cg = sp.csr_matrix((np.ones(ngt), (gb_all, np.arange(ngt))), shape=(nb, ngt))
    def dm(M):
        M = M.tocoo(); return ca.DM(ca.Sparsity.triplet(M.shape[0], M.shape[1], M.row.tolist(), M.col.tolist()), M.data)
    Cf, Ct, Cg = dm(Cf), dm(Ct), dm(Cg)
    pd_pu, qd_pu = Pd / base, Qd / base
    shed_frac = (S / ca.fmax(pd_pu, 1e-9)) if shed else 0
    Pload = pd_pu - (S if shed else 0)
    Qload = qd_pu * (1 - shed_frac) if shed else qd_pu
    gP = ca.mtimes(Cg, Pg) - Pload - Gs / base * V ** 2 - (ca.mtimes(Cf, Pf) + ca.mtimes(Ct, Pt))
    gQ = ca.mtimes(Cg, Qg) - Qload + Bs / base * V ** 2 - (ca.mtimes(Cf, Qf) + ca.mtimes(Ct, Qt))
    eb = np.where(on_bus)[0]
    cons = [gP[eb.tolist()], gQ[eb.tolist()]]
    lbg = [np.zeros(len(eb))] * 2; ubg = [np.zeros(len(eb))] * 2
    RA = np.where(rated[A])[0]
    if len(RA):
        r2 = (rate[A][RA] / base) ** 2
        cons += [Pf[RA.tolist()] ** 2 + Qf[RA.tolist()] ** 2, Pt[RA.tolist()] ** 2 + Qt[RA.tolist()] ** 2]
        lbg += [np.full(len(RA), -np.inf)] * 2; ubg += [r2, r2]
    g_all = ca.vertcat(*cons); lbg = np.concatenate(lbg); ubg = np.concatenate(ubg)
    if matpower:
        # gencost model 2: c2 P^2 + c1 P + c0 (P in MW)
        nc = GC[:, 3].astype(int); cost = 0
        for k in range(ng):
            co = GC[k, 4:4 + nc[k]]; Pmw = Pg[k] * base
            cost += sum(co[j] * Pmw ** (nc[k] - 1 - j) for j in range(nc[k]))
        obj = cost
    else:
        obj = ca.sum1(Pg) * base + (1000 * base * ca.sum1(S) if shed else 0)
    xvec = ca.vertcat(*vars_)
    lbx = np.concatenate([np.where(on_bus, vmin, 1.0), np.full(nb, -np.pi), np.where(uon, pmin_a, 0) / base, np.where(uon, qmin_a, 0) / base] + ([np.zeros(nb)] if shed else []))
    ubx = np.concatenate([np.where(on_bus, vmax, 1.0), np.full(nb, np.pi), np.where(uon, pmax_a, 0) / base, np.where(uon, qmax_a, 0) / base] + ([pd_pu] if shed else []))
    lbx[nb + ref] = ubx[nb + ref] = 0.0
    if x0 is None:
        x0 = np.concatenate([np.ones(nb), np.zeros(nb), (pmin_a + pmax_a) / 2 / base * uon, np.zeros(ngt)] + ([np.zeros(nb)] if shed else []))
    solver = ca.nlpsol('opf', 'ipopt', {'x': xvec, 'f': obj, 'g': g_all},
                       {'print_time': 0, 'ipopt.print_level': verbose, 'ipopt.max_iter': 500, 'ipopt.tol': 1e-6,
                        'ipopt.linear_solver': 'mumps'})
    t0 = time.time()
    sol = solver(x0=x0, lbx=lbx, ubx=ubx, lbg=lbg, ubg=ubg)
    st = solver.stats()
    xs = np.array(sol['x']).ravel()
    out = {'status': st['return_status'], 'success': bool(st['success']), 'sec': round(time.time() - t0, 1),
           'obj': float(sol['f'])}
    Vv = xs[:nb]; Pgv = xs[2 * nb:2 * nb + ngt] * base
    out.update({'gen_MW': float(Pgv.sum()), 'load_MW': float(Pd.sum()), 'vmin': float(Vv[on_bus].min()), 'vmax': float(Vv[on_bus].max())})
    if shed:
        out['shed_MW'] = float(xs[-nb:].sum() * base)
        sv = xs[-nb:] * base; top = np.argsort(-sv)[:10]
        out['top_shed'] = [(int(busnum[k]), round(float(sv[k]), 1)) for k in top if sv[k] > 0.1]
    out['losses_MW'] = out['gen_MW'] - (Pd.sum() - out.get('shed_MW', 0))
    thv = xs[nb:2 * nb]
    Vc = Vv * np.exp(1j * thv)
    If = Yff[A] * Vc[f[A]] + Yft[A] * Vc[t[A]]; It = Ytf[A] * Vc[f[A]] + Ytt[A] * Vc[t[A]]
    Sfa = np.abs(Vc[f[A]] * np.conj(If)) * base; Sta = np.abs(Vc[t[A]] * np.conj(It)) * base
    Smax = np.maximum(Sfa, Sta); ld = np.where(rated[A], Smax / np.where(rated[A], rate[A], 1), 0)
    order = np.argsort(-ld)[:6]
    out['top_loading'] = [(int(A[k]) + 1, round(float(ld[k]), 3)) for k in order]
    out['x'] = xs
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out_branch', type=int, nargs='*', default=[])
    ap.add_argument('--shed', action='store_true'); ap.add_argument('--matpower', action='store_true')
    ap.add_argument('--shunt_scale', type=float, default=0.3)
    ap.add_argument('--condenser', default='')
    ap.add_argument('--verbose', type=int, default=0)
    ap.add_argument('--rate', default='', help='line:MVA,... rating overrides')
    a = ap.parse_args()
    conds = [tuple(c.split(':')) for c in a.condenser.split(',') if c]
    rov = [tuple(c.split(':')) for c in a.rate.split(',') if c]
    r = build_and_solve(a.out_branch, a.shed, a.matpower, a.shunt_scale, conds, verbose=a.verbose, rate_over=rov)
    r.pop('x')
    print(json.dumps(r))
