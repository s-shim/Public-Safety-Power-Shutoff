"""AC Phase 1: repair a DC-secure network (an AC Phase 0 / DC-ARR solution) until it is AC N-1 secure.

AC criterion (opf): a state (base case or one outage in L_C) passes if an AC-OPF with corrective
re-dispatch, free voltage setpoints and load shedding serves at least Dmin (the AC counterpart of the
DC model of the paper). One AC-OPF takes about 1 s.

Ball repair: find a trouble spot (buses where the AC-OPF sheds load in the failing state, the ends of
the failing outage, or of a line whose outage breaks the DC criterion), re-energize every line of the
full network with both ends within radius r of the trouble buses, drop newly closed contingency lines
that are bridges, and repeat; r grows when no new trouble bus appears. Stops when the base case and every
outage pass the AC check, the DC check of the paper holds and no contingency line is a bridge. In the
worst case the ball covers the whole (AC-secure) full network, so the repair always ends.

    python repair_ac.py --inst 4 --start ../solver/results_arr_k0/opt_arr_n1354_inst4_paper_w54.csv
Library use (see arr_ac.py --pipeline):  init(inst); z, ok, info = repair(z)
"""
import argparse, os, sys, time, warnings
import numpy as np, pandas as pd, networkx as nx
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)

AC_RATES = (('434', 1050), ('1067', 1019), ('896', 338))
COND = (('5317', '500'),)
_g = {}


def init(inst):
    """load instance data and the DC routines of arr_ac.py (sys.argv is restored)."""
    global NB, NL, SRC, TGT, RISK, DMIN, DBAR, CONT, component, dc_check, has_contingency_bridge, LINE_ID, nodes, G, bpos, acopf
    if _g.get('inst') == inst:
        return
    saved = sys.argv
    sys.argv = ['arr_ac.py', '--inst', str(inst), '--no_ac']
    src = open(os.path.join(HERE, 'arr_ac.py')).read().split("if __name__ == '__main__':")[0]
    _g.clear(); _g.update({'__file__': os.path.join(HERE, 'arr_ac.py'), '__name__': 'arr_ac_lib'})
    exec(compile(src, 'arr_ac', 'exec'), _g)
    sys.argv = saved
    _g['inst'] = inst
    NB, NL, SRC, TGT, RISK, DMIN, DBAR, CONT = (_g[k] for k in ('NB', 'NL', 'SRC', 'TGT', 'RISK', 'DMIN', 'DBAR', 'CONT'))
    component, dc_check, has_contingency_bridge, LINE_ID, nodes = (
        _g[k] for k in ('component', 'dc_check', 'has_contingency_bridge', 'LINE_ID', 'nodes'))
    import acopf as _acopf
    acopf = _acopf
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
    f = acopf.build_and_solve
    r = f(out_branches=out, shed=True, on_bus=ob, on_br=obr, condensers=COND, rate_over=AC_RATES, x0=x0)
    if not r['success'] and out and x0 is None:
        rb = f(shed=True, on_bus=ob, on_br=obr, condensers=COND, rate_over=AC_RATES)
        if rb['success']:
            r = f(out_branches=out, shed=True, on_bus=ob, on_br=obr, condensers=COND, rate_over=AC_RATES, x0=rb['x'])
    served = DBAR[ob].sum() - r['shed_MW'] if r['success'] else -np.inf
    return r, served


def prune_bridges(z, new):
    """de-energize newly closed contingency lines that are bridges (their far side drops out)."""
    while True:
        _, on = component(z)
        H = nx.MultiGraph()
        for l in on:
            H.add_edge(SRC[l], TGT[l], key=l)
        bad = []
        for u, v in nx.bridges(nx.Graph(H)):
            ls = list(H[u][v])
            if len(ls) == 1 and CONT[ls[0]] and ls[0] in new:
                bad.append(ls[0])
        if not bad:
            return
        z[bad] = 0.0


def trouble_from_acopf(r):
    return [bpos[int(b)] for b, mw in (r.get('top_shed') or []) if mw > 1e-3]


def ball(trouble, r):
    near = set()
    for b in trouble:
        near |= set(nx.single_source_shortest_path_length(G, b, cutoff=r))
    nm = np.zeros(NB, bool); nm[list(near)] = True
    return nm[SRC] & nm[TGT]


def ac_states(ob, obr, order):
    """all outages of energized contingency lines, the most recently failed first; stop at the first failure."""
    states = [l + 1 for l in range(NL) if CONT[l] and obr[l]]
    sset = set(states)
    states = [s for s in order if s in sset] + [s for s in states if s not in set(order)]
    rows = []
    for c in states:
        _, sv = acopf_shed(ob, obr, out=(c,))
        rows.append((c, sv))
        if sv < DMIN:
            return False, rows
    return True, rows


def repair(z, margin=0.002, max_iter=500, log=print):
    """returns (repaired z, ok, info)."""
    z = z.copy()
    vb, on, ob, obr = masks(z)
    risk0 = RISK[on].sum(); t0 = time.time(); nadd = 0
    log('repair start: buses %d, lines %d, risk %.0f' % (len(vb), len(on), risk0))
    trouble, r, order, dc_order = [], 0, [], []
    ok = False
    for it in range(max_iter):
        rr, served = acopf_shed(ob, obr)
        if served < (1 + margin) * DMIN:
            why = 'base: AC-OPF served %.0f < %.0f' % (served, (1 + margin) * DMIN)
            tb = trouble_from_acopf(rr)
        else:
            acok, rows = ac_states(ob, obr, order)
            if acok:
                dcok, dwhy = dc_check(vb, on, dc_order)
                if dcok and not has_contingency_bridge(on):
                    ok = True
                    log('[%d] PASS: AC base %.0f and %d outages, DC ok, risk %.0f, %.0f s'
                        % (it, served, len(rows), RISK[on].sum(), time.time() - t0))
                    break
                # DC criterion broken by closed lines: the failing outage (dc_order[0]) is the trouble spot
                l = dc_order[0] if (dwhy == 'dc_cont' and dc_order) else None
                tb = [SRC[l], TGT[l]] if l is not None else []
                why = 'DC check fails (%s%s)' % (dwhy, '' if l is None else ', outage of line %d' % LINE_ID[l])
            else:
                c, sv = rows[-1]
                if c in order: order.remove(c)
                order.insert(0, c)
                r2, _ = acopf_shed(ob, obr, out=(c,))
                tb = trouble_from_acopf(r2) + [SRC[c - 1], TGT[c - 1]]
                why = 'outage of line %d fails after %d states (AC-OPF served %.0f)' % (c, len(rows), sv)
        new_t = [b for b in tb if b not in trouble]
        if not new_t:
            r += 1                                   # same trouble again: widen the ball
        trouble += new_t
        add = ball(trouble, r) & (z < 0.5)
        while not add.any() and r < NB:
            r += 1; add = ball(trouble, r) & (z < 0.5)
        if not add.any():
            log('nothing left to close; stop'); break
        z[add] = 1.0; nadd += int(add.sum())
        prune_bridges(z, set(np.flatnonzero(add).tolist()))
        vb, on, ob, obr = masks(z)
        log('[%d] %s -> r=%d, closed %d lines, now %d buses %d lines, risk %.0f, %.0f s'
            % (it, why, r, add.sum(), len(vb), len(on), RISK[on].sum(), time.time() - t0))
    info = dict(risk0=risk0, risk=RISK[on].sum(), buses=len(vb), lines=len(on), closed=nadd,
                seconds=time.time() - t0, ok=ok)
    return z, ok, info


def read_z(path):
    sol = pd.read_csv(path); val = dict(zip(sol['varName'], sol['varVal']))
    return np.array([1.0 if val.get('Z[%s]' % l, 0) > 0.5 else 0.0 for l in LINE_ID])


def write_z(z, path):
    _, _, ob, _ = masks(z)
    rows = [('X[%s]' % nodes['Node'][i], 1.0 if ob[i] else 0.0) for i in range(NB)]
    rows += [('Z[%s]' % LINE_ID[l], z[l]) for l in range(NL)]
    pd.DataFrame(rows, columns=['varName', 'varVal']).to_csv(path, index=False)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--inst', type=int, required=True)
    ap.add_argument('--start', required=True)
    ap.add_argument('--out', default=os.path.join(HERE, 'results_repair'))
    ap.add_argument('--margin', type=float, default=0.002, help='base case: AC served >= (1+margin) Dmin')
    ap.add_argument('--max_iter', type=int, default=500)
    a = ap.parse_args()
    init(a.inst)
    os.makedirs(a.out, exist_ok=True)
    z, ok, info = repair(read_z(a.start), a.margin, a.max_iter, log=lambda s: print(s, flush=True))
    print('repaired: risk %.0f -> %.0f (+%.0f, %d lines closed), %s, %.0f s'
          % (info['risk0'], info['risk'], info['risk'] - info['risk0'], info['closed'], 'OK' if ok else 'NOT OK', info['seconds']))
    tag = os.path.splitext(os.path.basename(a.start))[0].replace('opt_', '')
    write_z(z, os.path.join(a.out, 'opt_repaired_%s.csv' % tag))
