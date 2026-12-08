"""Repair a DC-secure network (e.g. a DC-ARR solution) until it is AC N-1 secure.

Greedy re-energizing of lines, guided by where an AC-OPF has to shed load:
  1. base case: AC-OPF that maximizes served demand (load shedding allowed, re-dispatch, voltages
     and MVA ratings enforced). While the AC maximum served demand is below Dmin, close lines near
     the buses with the largest shed.
  2. contingencies: ACChecker with the paper's demand model (served >= Dmin, as much as possible),
     hardest states first; for a failing outage c, an AC-OPF of that state locates the shed buses
     (or, if the AC-OPF serves Dmin, the buses with the lowest voltages / ends of the most loaded
     line of the power flow) and lines near them are closed. Repeat until every state passes.
Candidate moves near a trouble bus (within `--hops`): close a line between energized buses, or energize a
neighbouring bus with its two lowest-risk lines (one if it is not a contingency line). Each candidate is
evaluated (AC-OPF served demand, or the AC check of the failing state) and the move with the best gain
per unit risk is applied.
Every repaired network is also checked against the DC criterion of the paper.

    python repair_ac.py --inst 4 --start ../solver/results_arr_k0/opt_arr_n1354_inst4_paper_w54.csv
"""
import argparse, os, sys, time, warnings
import numpy as np, pandas as pd, networkx as nx
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)

ap = argparse.ArgumentParser()
ap.add_argument('--inst', type=int, required=True)
ap.add_argument('--start', required=True)
ap.add_argument('--out', default=os.path.join(HERE, 'results_repair'))
ap.add_argument('--margin', type=float, default=0.002, help='base-case AC served >= (1+margin) Dmin')
ap.add_argument('--hops', type=int, default=3)
ap.add_argument('--ncand', type=int, default=40, help='candidate moves evaluated per step (lowest risk first)')
ap.add_argument('--max_iter', type=int, default=500)
ap.add_argument('--criterion', choices=('opf', 'pf'), default='opf',
                help='opf: each state passes if an AC-OPF (re-dispatch, shedding allowed) serves >= Dmin; '
                     'pf: DC dispatch + AC power flow at fixed setpoints (ac_check.py)')
a = ap.parse_args()

sys.argv = ['arr_ac.py', '--inst', str(a.inst), '--no_ac']
_src = open(os.path.join(HERE, 'arr_ac.py')).read().split("if __name__ == '__main__':")[0]
_g = {'__file__': os.path.join(HERE, 'arr_ac.py'), '__name__': 'arr_ac_lib'}
exec(compile(_src, 'arr_ac', 'exec'), _g)
NB, NL, SRC, TGT, RISK, DMIN, DBAR = (_g[k] for k in ('NB', 'NL', 'SRC', 'TGT', 'RISK', 'DMIN', 'DBAR'))
component, dc_check, has_contingency_bridge, LINE_ID, nodes = (_g[k] for k in ('component', 'dc_check', 'has_contingency_bridge', 'LINE_ID', 'nodes'))
from ac_check import ACChecker
import acopf

AC_RATES = (('434', 1050), ('1067', 1019), ('896', 338))
COND = (('5317', '500'),)
busnum = acopf.load_m(os.path.join(HERE, 'case1354pegase.m'))['bus'][:, 0].astype(int) if hasattr(acopf, 'load_m') else None
if busnum is None:
    from load_case import load_m
    busnum = load_m(os.path.join(HERE, 'case1354pegase.m'))['bus'][:, 0].astype(int)
bpos = {b: k for k, b in enumerate(busnum)}

G = nx.MultiGraph(); G.add_nodes_from(range(NB))
for l in range(NL):
    G.add_edge(SRC[l], TGT[l], key=l)


def masks(z):
    vb, on = component(z)
    ob = np.zeros(NB, bool); ob[vb] = True
    obr = np.zeros(NL, bool); obr[on] = True
    return vb, on, ob, obr


def acopf_shed(ob, obr, out=(), x0=None):
    """max served demand by AC-OPF; on a solver failure retry from the base-case solution."""
    r = acopf.build_and_solve(out_branches=out, shed=True, on_bus=ob, on_br=obr, condensers=COND,
                              rate_over=AC_RATES, x0=x0)
    if not r['success'] and out and x0 is None:
        rb = acopf.build_and_solve(shed=True, on_bus=ob, on_br=obr, condensers=COND, rate_over=AC_RATES)
        if rb['success']:
            r = acopf.build_and_solve(out_branches=out, shed=True, on_bus=ob, on_br=obr, condensers=COND,
                                      rate_over=AC_RATES, x0=rb['x'])
    served = DBAR[ob].sum() - r['shed_MW'] if r['success'] else -np.inf
    return r, served


def candidates(z, ob, trouble):
    """moves near the trouble buses: an internal line (both ends energized), or a new bus u joined by its
    two lowest-risk lines to energized buses (one line suffices if it is not a contingency line)."""
    CONT = _g['CONT']
    near = {}
    for b in trouble:
        for u, d in nx.single_source_shortest_path_length(G, b, cutoff=a.hops).items():
            near[u] = min(d, near.get(u, 99))
    moves = {}
    for u in near:
        for _, v, l in G.edges(u, keys=True):
            if z[l] > 0.5:
                continue
            if ob[u] and ob[v]:
                moves[(l,)] = RISK[l]
            elif ob[u] != ob[v]:
                w = v if ob[u] else u           # the new bus
                links = sorted([m for _, x, m in G.edges(w, keys=True) if ob[x] and z[m] < 0.5], key=lambda m: RISK[m])
                if links and not CONT[links[0]]:
                    moves[(links[0],)] = RISK[links[0]]
                elif len(links) >= 2:
                    moves[tuple(links[:2])] = RISK[links[0]] + RISK[links[1]]
    return sorted(moves, key=lambda m: moves[m])[:a.ncand]


def prune_bridges(z, new):
    """de-energize newly closed contingency lines that are bridges (their far side drops out)."""
    CONT = _g['CONT']
    while True:
        _, on = component(z)
        H = nx.MultiGraph()
        for l in on:
            H.add_edge(SRC[l], TGT[l], key=l)
        bad = []
        for u, v in nx.bridges(nx.Graph(H)):
            ls = [k for k in H[u][v]]
            if len(ls) == 1 and CONT[ls[0]] and ls[0] in new:
                bad.append(ls[0])
        if not bad:
            return
        z[bad] = 0.0


def trouble_from_acopf(r):
    return [bpos[int(b)] for b, mw in (r.get('top_shed') or []) if mw > 1e-3]


def best_move(z, trouble, score):
    """apply the candidate move with the largest score gain per unit risk; score(z) -> (value, ok)."""
    vb, on, ob, obr = masks(z)
    base, _ = score(z)
    best = None
    for mv in candidates(z, ob, trouble):
        zt = z.copy(); zt[list(mv)] = 1.0
        val, ok = score(zt)
        rk = RISK[list(mv)].sum()
        key = (ok, (val - base) / max(rk, 1.0))
        if (ok or val > base + 1e-3) and (best is None or key > best[0]):
            best = (key, mv, val, ok)
    if best is None:
        return None
    z[list(best[1])] = 1.0
    return best


def main():
    os.makedirs(a.out, exist_ok=True)
    sol = pd.read_csv(a.start); val = dict(zip(sol['varName'], sol['varVal']))
    z = np.array([1.0 if val.get('Z[%s]' % l, 0) > 0.5 else 0.0 for l in LINE_ID])
    vb, on, ob, obr = masks(z)
    risk0 = RISK[on].sum()
    print('start: buses %d, lines %d, risk %.0f, DC %s' % (len(vb), len(on), risk0, dc_check(vb, on, [])[0]), flush=True)
    t0 = time.time(); added = []
    # ---- ball repair: re-energize every line of the full network within radius r of the trouble buses
    def ball(trouble, r):
        near = set()
        for b in trouble:
            near |= set(nx.single_source_shortest_path_length(G, b, cutoff=r))
        nm = np.zeros(NB, bool); nm[list(near)] = True
        return nm[SRC] & nm[TGT]

    trouble, r = [], 0
    ch = ACChecker(dmin=DMIN); order = []; ok = False
    for it in range(a.max_iter):
        rr, served = acopf_shed(ob, obr)
        if served < (1 + a.margin) * DMIN:
            state, why = None, 'base AC-OPF served %.0f' % served
            tb = trouble_from_acopf(rr)
        else:
            states = ch.states_of(obr)
            states = [s for s in order if s in set(states)] + [s for s in states if s not in set(order)]
            if a.criterion == 'pf':
                ok, rows = ch.check(ob, obr, states=states, early_exit=True)
            else:                       # AC-OPF: corrective re-dispatch, voltages free, served >= Dmin
                rows = []
                for c in [x for x in states if x is not None]:
                    _, svc = acopf_shed(ob, obr, out=(c,))
                    rows.append({'cont': c, 'pass': svc >= DMIN, 'served': svc})
                    if svc < DMIN:
                        break
                ok = all(x['pass'] for x in rows)
            if ok and dc_check(vb, on, [])[0] and not has_contingency_bridge(on):
                print('[%d] PASS: AC base %.0f, all %d states, DC ok, risk %.0f, %.0f s'
                      % (it, served, len(rows), RISK[on].sum(), time.time() - t0), flush=True)
                break
            ok = False
            last = rows[-1]; state = last.get('cont')
            if state in order: order.remove(state)
            order.insert(0, state)
            r2, sv2 = acopf_shed(ob, obr, out=(() if state is None else (state,)))
            tb = trouble_from_acopf(r2)
            if state is not None:
                tb += [SRC[state - 1], TGT[state - 1]]
            if 'worst_line' in last:
                tb += [SRC[last['worst_line'] - 1], TGT[last['worst_line'] - 1]]
            why = 'state %s fails after %d states (AC-OPF served %.0f)' % (state, len(rows), sv2)
        new_t = [b for b in tb if b not in trouble]
        if not new_t:
            r += 1                               # same trouble again: widen the ball
        trouble += new_t
        add = ball(trouble, r) & (z < 0.5)
        if not add.any():
            r += 1; add = ball(trouble, r) & (z < 0.5)
        z[add] = 1.0; added += list(np.flatnonzero(add))
        prune_bridges(z, set(np.flatnonzero(add).tolist()))
        vb, on, ob, obr = masks(z)
        print('[%d] %s -> r=%d, closed %d lines, now %d buses %d lines, risk %.0f, %.0f s'
              % (it, why, r, add.sum(), len(vb), len(on), RISK[on].sum(), time.time() - t0), flush=True)
    dc_ok = dc_check(vb, on, [])[0] and not has_contingency_bridge(on)
    print('repaired: risk %.0f -> %.0f (+%.0f, %d lines closed), AC %s, DC %s, %.0f s'
          % (risk0, RISK[on].sum(), RISK[on].sum() - risk0, len(added), ok, dc_ok, time.time() - t0), flush=True)
    rows = [('X[%s]' % nodes['Node'][i], 1.0 if ob[i] else 0.0) for i in range(NB)]
    rows += [('Z[%s]' % LINE_ID[l], z[l]) for l in range(NL)]
    tag = os.path.splitext(os.path.basename(a.start))[0].replace('opt_', '')
    pd.DataFrame(rows, columns=['varName', 'varVal']).to_csv(os.path.join(a.out, 'opt_repaired_%s.csv' % tag), index=False)


if __name__ == '__main__':
    main()
