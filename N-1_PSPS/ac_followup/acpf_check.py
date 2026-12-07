"""DC dispatch + AC power-flow check of a PEG-1354 network (base case and N-1 contingencies).

For each state (base case, or one contingency line removed):
  1. DC dispatch: DC-OPF with the paper's DC model (UC.jl reactances, adjusted rateA, 0 <= g <= gmax,
     all energized demand served if possible; shed penalized), minimizing generation cost.
  2. AC power flow (PYPOWER, Newton-Raphson) with that dispatch, MATPOWER case1354pegase AC data
     (R, X, B, taps, phase shifters, bus shunts, Vg setpoints, Q limits enforced), loads scaled as in
     UC.jl (P = UC.jl load, Q = Qd * P/Pd), losses distributed over dispatched units in proportion
     to their DC output (iterated), units with zero DC output switched off (optionally kept on).
  3. Report convergence, line MVA loading vs rating, voltage violations, Q-limit hits, losses.

Usage: python acpf_check.py [--opt opt_*.csv] [--keep_all_gens] [--contingencies] [--procs 2] --out tag
"""
import argparse, json, sys, time, warnings
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
warnings.filterwarnings('ignore')
import os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from load_case import load_m

DATA = os.path.join(HERE, '..', '..', 'matpower', 'case1354pegase')
ap = argparse.ArgumentParser()
ap.add_argument('--opt', default=None, help='solution file (X[i], Z[l]); default: full network')
ap.add_argument('--keep_all_gens', action='store_true', help='keep undispatched units on (as condensers)')
ap.add_argument('--contingencies', action='store_true')
ap.add_argument('--dispatch', default='cost', choices=['cost', 'minmax'], help='cost: min generation cost; minmax: minimize the largest unit utilization g/gmax')
ap.add_argument('--slackw', default='headroom', choices=['output', 'headroom'])
ap.add_argument('--shunt_scale', type=float, default=1.0, help='scale capacitive bus shunts (Bs>0)')
ap.add_argument('--vset', type=float, default=0, help='if >0, set all generator voltage setpoints to this value')
ap.add_argument('--limits', default=os.path.join(HERE, '..', '..', 'matpower', 'case1354pegase', 'limits_1354_adjusted.csv'))
ap.add_argument('--condenser', default='', help='bus:MVAr[:vset],... synchronous condensers (P=0)')
ap.add_argument('--vcap', action='store_true', help='cap generator voltage setpoints at the bus Vmax')
ap.add_argument('--dc_margin', type=float, default=1.0, help='DC dispatch uses rating*dc_margin')
ap.add_argument('--vset_file', default='', help='CSV bus,vm: voltage setpoints for units and condensers (e.g. from a base-case AC-OPF)')
ap.add_argument('--procs', type=int, default=2)
ap.add_argument('--out', required=True)
ap.add_argument('--limit', type=int, default=0, help='only first N contingencies (testing)')
args = ap.parse_args()

m = load_m(os.path.join(HERE, 'case1354pegase.m'))
BUS, GEN, BR = m['bus'].copy(), m['gen'].copy(), m['branch'].copy()
nodes = pd.read_csv('%s/nodes_1354.csv' % DATA)
lines = pd.read_csv('%s/lines_1354.csv' % DATA)
lim = pd.read_csv(args.limits).set_index('Line')
rate = lines['Line'].map(lim['Normal Flow Limit (MW)']).values.astype(float)   # 99999 = unrated
rated = rate < 99998
d_uc = nodes['Load'].values.astype(float)
gmax = nodes['max_generation'].values.astype(float)
nb, nl, ng = len(BUS), len(BR), len(GEN)
busnum = BUS[:, 0].astype(int)
bidx = {b: k for k, b in enumerate(busnum)}
fbus = np.array([bidx[int(b)] for b in BR[:, 0]]); tbus = np.array([bidx[int(b)] for b in BR[:, 1]])
gbus = np.array([bidx[int(b)] for b in GEN[:, 0]])
refk = int(np.where(BUS[:, 1] == 3)[0][0])
slack_gen = int(np.where(gbus == refk)[0][0])
xl = lines['Reactance'].values.astype(float)
# UC.jl marginal cost (linear approximation of the production cost curve)
J = json.load(open('%s/2017-02-01.json/2017-02-01.json' % DATA))
cost = np.zeros(ng)
for g in range(ng):
    G = J['Generators']['g%d' % (g + 1)]
    p, c = G['Production cost curve (MW)'], G['Production cost curve ($)']
    cost[g] = (c[-1] - c[0]) / max(p[-1] - p[0], 1e-6) if len(p) > 1 else c[0] / max(p[0], 1e-6)
gcap = gmax[gbus]

# energized set
if args.opt:
    sol = pd.read_csv(args.opt); val = dict(zip(sol.varName, sol.varVal))
    on_bus = np.array([val.get('X[%d]' % (k + 1), 0) > 0.5 for k in range(nb)])
    on_br = np.array([val.get('Z[%d]' % (l + 1), 0) > 0.5 for l in range(nl)])
else:
    on_bus = np.ones(nb, bool); on_br = np.ones(nl, bool)
dem = np.where(on_bus, d_uc, 0.0)
gon = on_bus[gbus]


def dc_dispatch(active):
    """min sum cost*g + 1e4*shed over energized buses; returns g (MW per unit), shed (MW)."""
    br = np.where(active)[0]; ab = np.where(on_bus)[0]; ai = {b: k for k, b in enumerate(ab)}
    gl = np.where(gon)[0]
    n, L, Gn = len(ab), len(br), len(gl)
    nv = n + L + Gn + n
    r, c, v = [], [], []
    for k, l in enumerate(br):
        r += [k, k, k]; c += [n + k, ai[fbus[l]], ai[tbus[l]]]; v += [xl[l], -1.0, 1.0]
    for k, l in enumerate(br):
        r += [L + ai[fbus[l]], L + ai[tbus[l]]]; c += [n + k, n + k]; v += [1.0, -1.0]
    for k, g in enumerate(gl):
        r.append(L + ai[gbus[g]]); c.append(n + L + k); v.append(-1.0)
    for k in range(n):
        r.append(L + k); c.append(n + L + Gn + k); v.append(-1.0)
    A = coo_matrix((v, (r, c)), shape=(L + n, nv)).tocsr()
    b = np.concatenate([np.zeros(L), -dem[ab]])
    bounds = [(None, None)] * n
    bounds[ai[refk] if refk in ai else 0] = (0, 0)
    bounds += [(-rate[l] * args.dc_margin, rate[l] * args.dc_margin) if rated[l] else (None, None) for l in br]
    bounds += [(0, gcap[g]) for g in gl] + [(0, dem[k]) for k in ab]
    if args.dispatch == 'cost':
        obj = np.concatenate([np.zeros(n + L), cost[gl], 1e4 * np.ones(n)])
        res = linprog(obj, A_eq=A, b_eq=b, bounds=bounds, method='highs')
    else:   # extra variable t: g_k - t*gmax_k <= 0, minimize t (+ shed penalty, tiny cost tie-break)
        Ac = A.tocoo(); A = coo_matrix((Ac.data, (Ac.row, Ac.col)), shape=(L + n, nv + 1)).tocsr()
        ub_r = np.repeat(np.arange(Gn), 2); ub_c = np.ravel(np.column_stack([n + L + np.arange(Gn), np.full(Gn, nv)]))
        ub_v = np.ravel(np.column_stack([np.ones(Gn), -gcap[gl]]))
        Aub = coo_matrix((ub_v, (ub_r, ub_c)), shape=(Gn, nv + 1)).tocsr()
        obj = np.concatenate([np.zeros(n + L), 1e-6 * cost[gl], 1e7 * np.ones(n), [1e3]])
        res = linprog(obj, A_ub=Aub, b_ub=np.zeros(Gn), A_eq=A, b_eq=b, bounds=bounds + [(0, 1)], method='highs')
    if res.status != 0:
        return None, None
    g = np.zeros(ng); g[gl] = res.x[n + L:n + L + Gn]
    return g, res.x[n + L + Gn:n + L + Gn + n].sum()


_NET = None
def _net():
    global _NET
    if _NET is None:
        import pandapower as pp
        from pandapower.converter.pypower import from_ppc
        ppc = {'version': '2', 'baseMVA': 100.0, 'bus': BUS, 'gen': GEN, 'branch': BR, 'gencost': m['gencost']}
        net = from_ppc(ppc, f_hz=50, validate_conversion=False)
        lk = net._from_ppc_lookups
        net._br_el = lk['branch'].element.astype(int).values
        net._br_ty = lk['branch'].element_type.values
        net._g_el = lk['gen'].element.astype(int).values
        net._g_ty = lk['gen'].element_type.values
        net.sgen['in_service'] = False                      # negative loads are zero in UC.jl data
        Pd = BUS[:, 2]
        sc = np.where(Pd > 0, d_uc / np.where(Pd > 0, Pd, 1), 0.0)
        qd = dict(zip(busnum, BUS[:, 3] * sc))
        net.load['p_mw'] = [dem[bidx[b]] for b in net.load.bus]
        net.load['q_mvar'] = [qd[b] if on_bus[bidx[b]] else 0.0 for b in net.load.bus]
        net.bus['in_service'] = [bool(on_bus[bidx[b]]) for b in net.bus.index]
        if args.shunt_scale != 1.0:
            cap = net.shunt.q_mvar < 0          # pandapower: q_mvar < 0 is capacitive
            net.shunt.loc[cap, 'q_mvar'] *= args.shunt_scale
        if args.vcap:
            vmx = dict(zip(busnum, BUS[:, 11]))
            net.gen['vm_pu'] = [min(v, vmx[b]) for v, b in zip(net.gen.vm_pu, net.gen.bus)]
            net.ext_grid['vm_pu'] = [min(v, vmx[b]) for v, b in zip(net.ext_grid.vm_pu, net.ext_grid.bus)]
        if args.vset_file:
            vs = dict(pd.read_csv(args.vset_file).values)
            net.gen['vm_pu'] = [vs[b] for b in net.gen.bus]; net.ext_grid['vm_pu'] = [vs[b] for b in net.ext_grid.bus]
        net._cond = []
        for c in [x for x in args.condenser.split(',') if x]:
            parts = c.split(':'); b, q = int(parts[0]), float(parts[1]); vs = float(parts[2]) if len(parts) > 2 else (dict(pd.read_csv(args.vset_file).values)[b] if args.vset_file else 1.03)
            e = pp.create_gen(net, b, p_mw=0.0, vm_pu=vs, min_q_mvar=-q, max_q_mvar=q, slack_weight=0.0)
            net._cond.append((e, -q, q))
        if args.vset > 0:
            net.gen['vm_pu'] = args.vset; net.ext_grid['vm_pu'] = args.vset
        _NET = net
    return _NET


def ac_pf(active, g_dc):
    import pandapower as pp
    net = _net()
    isl = net._br_ty == 'line'
    net.line.loc[net._br_el[isl], 'in_service'] = active[isl]
    net.trafo.loc[net._br_el[~isl], 'in_service'] = active[~isl]
    on = gon & ((g_dc > 0.1) | args.keep_all_gens)
    on[slack_gen] = True
    for g in range(ng):
        tab = net.gen if net._g_ty[g] == 'gen' else net.ext_grid
        e = net._g_el[g]
        tab.at[e, 'in_service'] = bool(on[g])
        tab.at[e, 'slack_weight'] = (float(max(g_dc[g], 0.0)) if args.slackw == 'output' else float(max(gcap[g] - g_dc[g], 0.0))) if on[g] else 0.0
        if net._g_ty[g] == 'gen':
            tab.at[e, 'p_mw'] = float(g_dc[g])
    from qlim import runpp_qlim, restore
    restore(net)
    gidx = [(net._g_ty[g], int(net._g_el[g])) for g in range(ng)] + [('gen', e) for e, _, _ in net._cond]
    qmn = np.concatenate([GEN[:, 4], [a for _, a, _ in net._cond]]); qmx = np.concatenate([GEN[:, 3], [b for _, _, b in net._cond]])
    ok, nsw = runpp_qlim(net, qmn, qmx, gidx, distributed_slack=True, numba=True)
    if not ok:
        return {'converged': False, 'units_on': int(on.sum()), 'q_switched': nsw}
    S = np.zeros(nl); P = np.zeros(nl)
    rl = net.res_line.loc[net._br_el[isl]]; rt = net.res_trafo.loc[net._br_el[~isl]]
    S[isl] = np.maximum(np.hypot(rl.p_from_mw, rl.q_from_mvar), np.hypot(rl.p_to_mw, rl.q_to_mvar)); P[isl] = rl.pl_mw
    S[~isl] = np.maximum(np.hypot(rt.p_hv_mw, rt.q_hv_mvar), np.hypot(rt.p_lv_mw, rt.q_lv_mvar)); P[~isl] = rt.pl_mw
    S = np.nan_to_num(S) * active; P = np.nan_to_num(P) * active
    load = np.where(rated & active, S / rate, 0)
    vm = np.array([net.res_bus.vm_pu.at[b] for b in busnum]); vb = on_bus
    vlo = (vm < BUS[:, 12] - 1e-4) & vb; vhi = (vm > BUS[:, 11] + 1e-4) & vb
    v9 = ((vm < 0.9) | (vm > 1.1)) & vb
    pg = np.zeros(ng); qg = np.zeros(ng)
    for g in range(ng):
        e = net._g_el[g]
        res = net.res_gen if net._g_ty[g] == 'gen' else net.res_ext_grid
        if on[g] and (net._g_ty[g] != 'gen' or net.gen.at[e, 'in_service']):
            pg[g] = res.at[e, 'p_mw']; qg[g] = res.at[e, 'q_mvar']
        elif on[g]:
            sg = net.sgen[(net.sgen.get('qlim') == True) & (net.sgen.bus == net.gen.at[e, 'bus'])]
            pg[g] = net.res_sgen.p_mw.loc[sg.index].sum(); qg[g] = net.res_sgen.q_mvar.loc[sg.index].sum()
    qmax, qmin = GEN[:, 3], GEN[:, 4]
    qex = np.where(on, np.maximum(qg - qmax, 0) + np.maximum(qmin - qg, 0), 0)
    qex = np.where(np.isfinite(qex), qex, 0)
    pex = np.where(on, np.maximum(pg - gcap, 0), 0)
    return {'converged': True, 'max_loading': float(load.max()), 'n_over100': int((load > 1.0 + 1e-6).sum()),
            'worst_line': int(np.argmax(load)) + 1, 'n_vlow': int(vlo.sum()), 'n_vhigh': int(vhi.sum()),
            'n_v_outside_0.9_1.1': int(v9.sum()), 'vmin': float(vm[vb].min()), 'vmax': float(vm[vb].max()),
            'losses_MW': float(P.sum()), 'gen_total_MW': float(pg.sum()),
            'n_q_viol': int((qex > 1e-3).sum()), 'q_excess_MVAr': float(qex.sum()),
            'n_p_over_max': int((pex > 1e-3).sum()), 'units_on': int(on.sum()), 'q_switched': nsw}


def state(c):
    active = on_br.copy()
    if c is not None:
        active[c] = False
    t = time.time()
    g, shed = dc_dispatch(active)
    if g is None:
        return {'cont': c, 'dc_ok': False}
    out = {'cont': None if c is None else c + 1, 'dc_ok': True, 'dc_shed_MW': float(shed),
           'dc_gen_MW': float(g.sum())}
    out.update(ac_pf(active, g)); out['sec'] = time.time() - t
    return out


if __name__ == '__main__':
    base = state(None)
    print(json.dumps(base, indent=1)); sys.stdout.flush()
    rows = [base]
    if args.contingencies:
        cl = [l for l in range(nl) if lines['Vulnerable?'].iloc[l] == 1 and on_br[l]]
        if args.limit: cl = cl[:args.limit]
        with Pool(args.procs) as p:
            for k, r in enumerate(p.imap_unordered(state, cl, chunksize=4)):
                rows.append(r)
                if (k + 1) % 100 == 0:
                    print('done', k + 1, '/', len(cl), time.strftime('%H:%M:%S')); sys.stdout.flush()
    pd.DataFrame(rows).to_csv(os.path.join(HERE, 'results', 'acpf_%s.csv' % args.out), index=False)
