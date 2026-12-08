"""DC dispatch + AC power-flow security check for PEG-1354 networks (follow-up study).

For a network (energized buses and branches) and a list of states (None = base case, k = branch k out):
  1. DC dispatch (paper's DC model, rated branches |f| <= rating, 0 <= g <= gmax, all energized
     demand served if possible): minimize the largest unit utilization max_g g/gmax (spreads
     generation over all units), shed penalized.
  2. AC power flow (pandapower, Newton-Raphson) with that dispatch on the MATPOWER case1354pegase AC
     data; loads at the UC.jl level (Q scaled with P); capacitive bus shunts scaled; all units of
     energized buses on for voltage control, with Q limits enforced by PV->PQ switching; losses
     distributed over units in proportion to their headroom; optional synchronous condensers;
     voltage setpoints from a CSV (e.g. a base-case AC-OPF).
  3. A state passes if the AC power flow converges, every rated branch is within its MVA rating
     and every energized bus is within its voltage limits.

check(on_bus, on_br, states, early_exit=True) evaluates the states in the given order and, with
early_exit, stops at the first failure (order the states hardest first, as in ARR).
"""
import json, os, time, warnings
import numpy as np, pandas as pd
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
from load_case import load_m

DATA = os.path.join(HERE, '..', '..', 'matpower', 'case1354pegase')


class ACChecker:
    def __init__(self, limits=os.path.join(HERE, 'limits_1354_ac.csv'), condensers=(('5317', '500'),),
                 vset_file=os.path.join(HERE, 'vset_opf_base.csv'), shunt_scale=0.3,
                 vtol=1e-4, ltol=1e-6, dmin=None):
        m = load_m(os.path.join(HERE, 'case1354pegase.m'))
        self.m = m
        self.BUS, self.GEN, self.BR = m['bus'], m['gen'], m['branch']
        nodes = pd.read_csv(os.path.join(DATA, 'nodes_1354.csv'))
        lines = pd.read_csv(os.path.join(DATA, 'lines_1354.csv'))
        lim = pd.read_csv(limits).set_index('Line')
        self.rate = lines['Line'].map(lim['Normal Flow Limit (MW)']).values.astype(float)
        self.rated = self.rate < 99998
        self.cont = lines['Vulnerable?'].values == 1
        self.d_uc = nodes['Load'].values.astype(float)
        self.gmax = nodes['max_generation'].values.astype(float)
        self.nb, self.nl, self.ng = len(self.BUS), len(self.BR), len(self.GEN)
        self.busnum = self.BUS[:, 0].astype(int)
        self.bidx = {b: k for k, b in enumerate(self.busnum)}
        self.fbus = np.array([self.bidx[int(b)] for b in self.BR[:, 0]])
        self.tbus = np.array([self.bidx[int(b)] for b in self.BR[:, 1]])
        self.gbus = np.array([self.bidx[int(b)] for b in self.GEN[:, 0]])
        self.refk = int(np.where(self.BUS[:, 1] == 3)[0][0])
        self.slack_gen = int(np.where(self.gbus == self.refk)[0][0])
        self.xl = lines['Reactance'].values.astype(float)
        J = json.load(open(os.path.join(DATA, '2017-02-01.json', '2017-02-01.json')))
        cost = np.zeros(self.ng)
        for g in range(self.ng):
            G = J['Generators']['g%d' % (g + 1)]
            p, c = G['Production cost curve (MW)'], G['Production cost curve ($)']
            cost[g] = (c[-1] - c[0]) / max(p[-1] - p[0], 1e-6) if len(p) > 1 else c[0] / max(p[0], 1e-6)
        self.cost = cost
        self.gcap = self.gmax[self.gbus]
        self.condensers = [(int(b), float(q)) for b, q in condensers]
        self.vset = dict(pd.read_csv(vset_file).values) if vset_file else None
        self.shunt_scale = shunt_scale
        self.vtol, self.ltol = vtol, ltol
        self.dmin = dmin          # None: serve all energized demand; else total served >= dmin (free demand)
        self._net = None
        self._key = None

    # ---------- DC dispatch ----------
    def dc_dispatch(self, on_bus, active):
        fbus, tbus, gbus, rate, rated, xl, gcap = self.fbus, self.tbus, self.gbus, self.rate, self.rated, self.xl, self.gcap
        dem = np.where(on_bus, self.d_uc, 0.0)
        gon = on_bus[gbus]
        br = np.where(active)[0]; ab = np.where(on_bus)[0]; ai = {b: k for k, b in enumerate(ab)}
        gl = np.where(gon)[0]
        n, L, Gn = len(ab), len(br), len(gl)
        nv = n + L + Gn + n + 1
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
        ub_r = np.repeat(np.arange(Gn), 2)
        ub_c = np.ravel(np.column_stack([n + L + np.arange(Gn), np.full(Gn, nv - 1)]))
        ub_v = np.ravel(np.column_stack([np.ones(Gn), -gcap[gl]]))
        Aub = coo_matrix((ub_v, (ub_r, ub_c)), shape=(Gn, nv)).tocsr()
        bounds = [(None, None)] * n
        bounds[ai[self.refk] if self.refk in ai else 0] = (0, 0)
        bounds += [(-rate[l], rate[l]) if rated[l] else (None, None) for l in br]
        bounds += [(0, gcap[g]) for g in gl] + [(0, dem[k]) for k in ab] + [(0, 1)]
        if self.dmin is None:
            obj = np.concatenate([np.zeros(n + L), 1e-6 * self.cost[gl], 1e7 * np.ones(n), [1e3]])
            res = linprog(obj, A_ub=Aub, b_ub=np.zeros(Gn), A_eq=A, b_eq=b, bounds=bounds, method='highs')
        else:
            # paper's demand model: shed s_i in [0, d_i] allowed, total served sum(d - s) >= dmin;
            # shedding is still penalized, so as much demand as possible is served (no artificial light load)
            row = coo_matrix((np.ones(n), (np.zeros(n, int), n + L + Gn + np.arange(n))), shape=(1, nv)).tocsr()
            from scipy.sparse import vstack
            Aub2 = vstack([Aub, row]).tocsr()
            bub2 = np.concatenate([np.zeros(Gn), [dem[ab].sum() - self.dmin]])
            obj = np.concatenate([np.zeros(n + L), 1e-6 * self.cost[gl], 1e7 * np.ones(n), [1e3]])
            res = linprog(obj, A_ub=Aub2, b_ub=bub2, A_eq=A, b_eq=b, bounds=bounds, method='highs')
            if res.status != 0:
                return None, None, None
        if res.status != 0:
            return None, None, None
        g = np.zeros(self.ng); g[gl] = res.x[n + L:n + L + Gn]
        served = np.zeros(self.nb); served[ab] = dem[ab] - res.x[n + L + Gn:n + L + Gn + n]
        shed = 0.0 if self.dmin is not None else float(res.x[n + L + Gn:n + L + Gn + n].sum())
        return g, shed, served

    # ---------- AC model ----------
    def _build(self, on_bus):
        import pandapower as pp
        from pandapower.converter.pypower import from_ppc
        BUS, GEN, BR, m = self.BUS, self.GEN, self.BR, self.m
        net = from_ppc({'version': '2', 'baseMVA': 100.0, 'bus': BUS, 'gen': GEN, 'branch': BR, 'gencost': m['gencost']},
                       f_hz=50, validate_conversion=False)
        lk = net._from_ppc_lookups
        net._br_el = lk['branch'].element.astype(int).values; net._br_ty = lk['branch'].element_type.values
        net._g_el = lk['gen'].element.astype(int).values; net._g_ty = lk['gen'].element_type.values
        net.sgen['in_service'] = False
        P0 = BUS[:, 2]
        sc = np.where(P0 > 0, self.d_uc / np.where(P0 > 0, P0, 1), 0.0)
        qd = dict(zip(self.busnum, BUS[:, 3] * sc))
        net._qratio = np.array([qd[b] / self.d_uc[self.bidx[b]] if self.d_uc[self.bidx[b]] > 0 else 0.0 for b in net.load.bus])
        net._lbus = np.array([self.bidx[b] for b in net.load.bus])
        dem = np.where(on_bus, self.d_uc, 0.0)
        net.load['p_mw'] = [dem[self.bidx[b]] for b in net.load.bus]
        net.load['q_mvar'] = [qd[b] if on_bus[self.bidx[b]] else 0.0 for b in net.load.bus]
        net.bus['in_service'] = [bool(on_bus[self.bidx[b]]) for b in net.bus.index]
        cap = net.shunt.q_mvar < 0
        net.shunt.loc[cap, 'q_mvar'] *= self.shunt_scale
        net.shunt['in_service'] = [bool(on_bus[self.bidx[b]]) for b in net.shunt.bus]
        if self.vset:
            net.gen['vm_pu'] = [self.vset[b] for b in net.gen.bus]
            net.ext_grid['vm_pu'] = [self.vset[b] for b in net.ext_grid.bus]
        net._cond = []
        for b, q in self.condensers:
            if not on_bus[self.bidx[b]]:
                continue
            vs = self.vset[b] if self.vset else 1.03
            e = pp.create_gen(net, b, p_mw=0.0, vm_pu=vs, min_q_mvar=-q, max_q_mvar=q, slack_weight=0.0)
            net._cond.append((e, -q, q))
        return net

    def _get_net(self, on_bus):
        key = on_bus.tobytes()
        if self._key != key:
            self._net = self._build(on_bus); self._key = key
        return self._net

    def ac_pf(self, on_bus, active, g_dc, served=None):
        from qlim import runpp_qlim, restore
        net = self._get_net(on_bus)
        if served is not None:
            p = served[net._lbus]; net.load['p_mw'] = p; net.load['q_mvar'] = p * net._qratio
        GEN, BUS, gcap, rate, rated, ng, nl = self.GEN, self.BUS, self.gcap, self.rate, self.rated, self.ng, self.nl
        restore(net)
        isl = net._br_ty == 'line'
        net.line.loc[net._br_el[isl], 'in_service'] = active[isl]
        net.trafo.loc[net._br_el[~isl], 'in_service'] = active[~isl]
        on = on_bus[self.gbus].copy(); on[self.slack_gen] = True
        for g in range(ng):
            tab = net.gen if net._g_ty[g] == 'gen' else net.ext_grid
            e = net._g_el[g]
            tab.at[e, 'in_service'] = bool(on[g])
            tab.at[e, 'slack_weight'] = float(max(gcap[g] - g_dc[g], 0.0)) if on[g] else 0.0
            if net._g_ty[g] == 'gen':
                tab.at[e, 'p_mw'] = float(g_dc[g])
        gidx = [(net._g_ty[g], int(net._g_el[g])) for g in range(ng)] + [('gen', e) for e, _, _ in net._cond]
        qmn = np.concatenate([GEN[:, 4], [a for _, a, _ in net._cond]])
        qmx = np.concatenate([GEN[:, 3], [b for _, _, b in net._cond]])
        ok, nsw = runpp_qlim(net, qmn, qmx, gidx, distributed_slack=True, numba=True)
        if not ok:
            return {'converged': False}
        S = np.zeros(nl); P = np.zeros(nl)
        rl = net.res_line.loc[net._br_el[isl]]; rt = net.res_trafo.loc[net._br_el[~isl]]
        S[isl] = np.maximum(np.hypot(rl.p_from_mw, rl.q_from_mvar), np.hypot(rl.p_to_mw, rl.q_to_mvar)); P[isl] = rl.pl_mw
        S[~isl] = np.maximum(np.hypot(rt.p_hv_mw, rt.q_hv_mvar), np.hypot(rt.p_lv_mw, rt.q_lv_mvar)); P[~isl] = rt.pl_mw
        S = np.nan_to_num(S) * active; P = np.nan_to_num(P) * active
        load = np.where(rated & active, S / rate, 0)
        vm = net.res_bus.vm_pu.reindex(self.busnum).values; vb = on_bus
        vlo = (vm < BUS[:, 12] - self.vtol) & vb; vhi = (vm > BUS[:, 11] + self.vtol) & vb
        return {'converged': True, 'max_loading': float(load.max()), 'n_over100': int((load > 1 + self.ltol).sum()),
                'worst_line': int(np.argmax(load)) + 1, 'n_vlow': int(vlo.sum()), 'n_vhigh': int(vhi.sum()),
                'vmin': float(np.nanmin(vm[vb])), 'vmax': float(np.nanmax(vm[vb])), 'losses_MW': float(P.sum()),
                'q_switched': nsw}

    def state(self, on_bus, on_br, c):
        active = on_br.copy()
        if c is not None:
            active[c - 1] = False
        t = time.time()
        g, shed, served = self.dc_dispatch(on_bus, active)
        out = {'cont': c}
        if g is None:
            out.update({'dc_ok': False, 'pass': False}); return out
        out.update({'dc_ok': True, 'dc_shed_MW': shed})
        if shed >= 0.1:                      # DC already fails: skip the AC power flow
            out.update({'pass': False, 'sec': time.time() - t}); return out
        out.update(self.ac_pf(on_bus, active, g, served))
        out['pass'] = bool(shed < 0.1 and out.get('converged') and out['n_over100'] == 0
                           and out['n_vlow'] == 0 and out['n_vhigh'] == 0)
        out['sec'] = time.time() - t
        return out

    def states_of(self, on_br):
        """base case and every energized contingency branch (1-based)."""
        return [None] + [l + 1 for l in range(self.nl) if self.cont[l] and on_br[l]]

    def check(self, on_bus, on_br, states=None, early_exit=True):
        if not on_bus[self.refk]:
            return False, [{'cont': None, 'pass': False, 'reason': 'slack bus de-energized'}]
        if states is None:
            states = self.states_of(on_br)
        rows = []
        for c in states:
            r = self.state(on_bus, on_br, c); rows.append(r)
            if early_exit and not r['pass']:
                return False, rows
        return all(r['pass'] for r in rows), rows
