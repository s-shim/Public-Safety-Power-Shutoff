"""ARR risk reduction from the full network under DC and AC N-1 security (follow-up study).

Phase 2 of adaptive randomized rounding only: the search starts from the (reinforced) full network,
which is N-1 secure in both senses, and accepts a candidate network only if it has lower risk and
  1. it is topologically N-1 connected (no energized contingency line is a bridge),
  2. DC check (as in the paper, Section 5.5): the maximum served demand is at least Dmin in the base
     case and after every single outage in L_C (corrective re-dispatch), and
  3. AC check (ac_check.py): with a DC dispatch that serves all energized demand and spreads generation
     over the units, the AC power flow converges and respects branch MVA ratings and bus voltage limits
     in the base case and after every single outage in L_C.
Both checks evaluate the states that failed most often first and stop at the first failure.
ARR as in the paper: seed starts at the centroid (0.5) and resets to the centroid; it moves towards the
best network by exponential smoothing with decelerator 1/(1+exp(4 RMSD)); reset probability
min(1, n/20) RMSD after n repeated draws. Workers are independent (own random stream, no sharing) as in
the paper, or, with --share, adopt the lowest-risk network accepted by any worker.
Cost: a rejected candidate is cheap (early exit); an accepted one needs the full DC check (~100 s) and
the full AC check (~1,290 power flows, ~10 min) on one core.

    python arr_ac.py --inst 1 --workers 64 --total 165600 --out results_arr_ac [--share]

Pipeline (--pipeline T0): every worker independently runs
  AC Phase 0  DC ARR phase 2 from --start (default: the full network), DC check only, for T0 seconds;
  AC Phase 1  repair_ac.repair of its own Phase 0 network (AC-OPF criterion);
  AC Phase 2  ARR phase 2 from its repaired network, DC check then AC-OPF check (OPFChecker), until --total.
    python arr_ac.py --inst 4 --workers 64 --pipeline 86400 --total 174600 --out results_pipeline/inst4
"""
import argparse, math, os, sys, time
import multiprocessing as mp
import numpy as np, pandas as pd, networkx as nx
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
DATA = os.path.join(HERE, '..', '..', 'matpower', 'case1354pegase')

ap = argparse.ArgumentParser()
ap.add_argument('--inst', type=int, required=True)
ap.add_argument('--limits', default=os.path.join(HERE, 'limits_1354_ac.csv'))
ap.add_argument('--ratio', type=float, default=0.9)
ap.add_argument('--workers', type=int, default=os.cpu_count())
ap.add_argument('--total', type=float, default=165600, help='wall-clock budget per worker (s)')
ap.add_argument('--seed', type=int, default=0)
ap.add_argument('--out', default=os.path.join(HERE, 'results_arr_ac'))
ap.add_argument('--unlimited', type=float, default=99999)
ap.add_argument('--share', action='store_true', help='workers adopt the best network found by any worker')
ap.add_argument('--start', default='full', help="'full' or an opt_*.csv network (e.g. from repair_ac.py)")
ap.add_argument('--criterion', choices=('opf', 'pf'), default='pf',
                help='AC check per state: pf = DC dispatch + AC power flow (ac_check.py); '
                     'opf = AC-OPF with re-dispatch and shedding serves >= Dmin (as the DC model of the paper)')
ap.add_argument('--pipeline', type=float, default=0,
                help='seconds of AC Phase 0; if > 0 every worker runs AC Phase 0 (DC only) -> AC Phase 1 '
                     '(repair_ac) -> AC Phase 2 (DC + AC-OPF check) until --total')
ap.add_argument('--skip_p0', action='store_true',
                help='pipeline without AC Phase 0: worker w repairs --start (may contain {w}) and runs AC Phase 2')
ap.add_argument('--no_ac', action='store_true', help='DC check only (for comparison)')
args = ap.parse_args()
UNL = args.unlimited

nodes = pd.read_csv(os.path.join(DATA, 'nodes_1354.csv'))
lines = pd.read_csv(os.path.join(DATA, 'lines_1354_inst%d.csv' % args.inst))
lim = pd.read_csv(args.limits).set_index('Line')
for col in ('Normal Flow Limit (MW)', 'Emergency Flow Limit (MW)'):
    lines[col] = lines['Line'].map(lim[col])
NB, NL = len(nodes), len(lines)
bidx = {b: k for k, b in enumerate(nodes['Node'])}
SRC = lines['Source'].map(bidx).to_numpy(); TGT = lines['Target'].map(bidx).to_numpy()
X = lines['Reactance'].to_numpy(float)
UN = lines['Normal Flow Limit (MW)'].to_numpy(float); UE = lines['Emergency Flow Limit (MW)'].to_numpy(float)
CONT = lines['Vulnerable?'].to_numpy() == 1
RISK = lines['Risk'].to_numpy(float)
DBAR = nodes['Load'].clip(lower=0).to_numpy(float); GBAR = nodes['max_generation'].clip(lower=0).to_numpy(float)
REF = bidx[1]
DMIN = args.ratio * min(DBAR.sum(), GBAR.sum())
LINE_ID = lines['Line'].to_numpy()


def component(z):
    on = np.flatnonzero(z > 0.5)
    A = csr_matrix((np.ones(len(on)), (SRC[on], TGT[on])), shape=(NB, NB))
    _, lab = connected_components(A, directed=False)
    vb = lab == lab[REF]
    on = on[vb[SRC[on]]]
    return np.flatnonzero(vb), on


def has_contingency_bridge(on):
    G = nx.Graph(); mult = {}
    for l in on:
        e = (min(SRC[l], TGT[l]), max(SRC[l], TGT[l])); mult[e] = mult.get(e, 0) + 1; G.add_edge(*e)
    br = set(nx.bridges(G))
    for l in on:
        if CONT[l]:
            e = (min(SRC[l], TGT[l]), max(SRC[l], TGT[l]))
            if mult[e] == 1 and (e in br or (e[1], e[0]) in br):
                return True
    return False


def served(vbus, act, U):
    nb, nl = len(vbus), len(act)
    pos = -np.ones(NB, dtype=int); pos[vbus] = np.arange(nb)
    gen = vbus[GBAR[vbus] > 0]; ng = len(gen)
    a, b = pos[SRC[act]], pos[TGT[act]]; k = np.arange(nl)
    rows = np.concatenate([k, k, k, nl + a, nl + b, nl + pos[gen], nl + np.arange(nb), [nl + nb]])
    cols = np.concatenate([nb + k, a, b, nb + k, nb + k, nb + nl + np.arange(ng), nb + nl + ng + np.arange(nb), [pos[REF]]])
    vals = np.concatenate([X[act], -np.ones(nl), np.ones(nl), np.ones(nl), -np.ones(nl), -np.ones(ng), np.ones(nb), [1.0]])
    A = coo_matrix((vals, (rows, cols)), shape=(nl + nb + 1, nb + nl + ng + nb)).tocsr()
    u = U[act]
    lo = np.concatenate([np.full(nb, -np.inf), np.where(u >= UNL, -np.inf, -u), np.zeros(ng), np.zeros(nb)])
    hi = np.concatenate([np.full(nb, np.inf), np.where(u >= UNL, np.inf, u), GBAR[gen], DBAR[vbus]])
    c = np.zeros(nb + nl + ng + nb); c[nb + nl + ng:] = -1.0
    res = linprog(c, A_eq=A, b_eq=np.zeros(nl + nb + 1), bounds=np.column_stack([lo, hi]), method='highs')
    return -res.fun if res.status == 0 else 0.0


def dc_check(vbus, on, order):
    """True if served demand >= DMIN in the base case and after every energized contingency."""
    if min(DBAR[vbus].sum(), GBAR[vbus].sum()) < DMIN or served(vbus, on, UN) < DMIN:
        return False, 'dc_base'
    onset = set(on.tolist())
    cl = [l for l in order if l in onset]
    seen = set(cl); cl += [l for l in on if CONT[l] and l not in seen]
    for l in cl:
        if served(vbus, on[on != l], UE) < DMIN:
            if l in order: order.remove(l)
            order.insert(0, l)
            return False, 'dc_cont'
    return True, 'ok'


def ac_check(checker, vbus, on, order):
    on_bus = np.zeros(NB, bool); on_bus[vbus] = True
    on_br = np.zeros(NL, bool); on_br[on] = True
    states = checker.states_of(on_br)
    first = [s for s in order if s in set(states)]
    states = first + [s for s in states if s not in set(first)]
    ok, rows = checker.check(on_bus, on_br, states=states, early_exit=True)
    if not ok:
        s = rows[-1].get('cont')
        if s in order: order.remove(s)
        order.insert(0, s)
    return ok, len(rows)


AC_RATES = (('434', 1050), ('1067', 1019), ('896', 338))


class OPFChecker:
    """a state passes if an AC-OPF (re-dispatch, voltages free, load shedding allowed) serves >= Dmin."""
    def __init__(self):
        import acopf
        self.acopf = acopf

    def served(self, on_bus, on_br, out=(), x0=None):
        f = self.acopf.build_and_solve
        r = f(out_branches=out, shed=True, on_bus=on_bus, on_br=on_br, condensers=(('5317', '500'),),
              rate_over=AC_RATES, x0=x0)
        if not r['success'] and out and x0 is None:
            rb = f(shed=True, on_bus=on_bus, on_br=on_br, condensers=(('5317', '500'),), rate_over=AC_RATES)
            if rb['success']:
                r = f(out_branches=out, shed=True, on_bus=on_bus, on_br=on_br, condensers=(('5317', '500'),),
                      rate_over=AC_RATES, x0=rb['x'])
        return DBAR[on_bus].sum() - r['shed_MW'] if r['success'] else -np.inf

    def states_of(self, on_br):
        return [None] + [l + 1 for l in range(NL) if CONT[l] and on_br[l]]

    def check(self, on_bus, on_br, states=None, early_exit=True):
        rows = []
        for c in (states if states is not None else self.states_of(on_br)):
            sv = self.served(on_bus, on_br, () if c is None else (c,))
            rows.append({'cont': c, 'pass': sv >= DMIN, 'served': sv})
            if early_exit and sv < DMIN:
                return False, rows
        return all(r['pass'] for r in rows), rows


def load_start(w=0):
    if args.start == 'full' or not os.path.exists(args.start.format(w=w)):
        if args.start != 'full':
            print('worker %d: %s not found, starting from the full network' % (w, args.start.format(w=w)), flush=True)
        return np.ones(NL)
    sol = pd.read_csv(args.start.format(w=w)); val = dict(zip(sol['varName'], sol['varVal']))
    return np.array([1.0 if val.get('Z[%s]' % l, 0) > 0.5 else 0.0 for l in LINE_ID])


def save(z, w, tag):
    vbus, on = component(z)
    vs = set(vbus.tolist())
    rows = [('X[%s]' % nodes['Node'][i], 1.0 if i in vs else 0.0) for i in range(NB)]
    rows += [('Z[%s]' % LINE_ID[l], 1.0 if z[l] > 0.5 else 0.0) for l in range(NL)]
    pd.DataFrame(rows, columns=['varName', 'varVal']).to_csv(
        os.path.join(args.out, 'opt_arr_ac_inst%d_w%d%s.csv' % (args.inst, w, tag)), index=False)


def search(w, z_start, checker, t_end, stage, t0, logpath, lock, shared):
    """ARR phase 2 from z_start until t_end; a candidate must pass topology, DC and (if checker) AC checks."""
    import warnings; warnings.filterwarnings('ignore')
    rng = np.random.default_rng(args.seed * 1000 + w + 100000 * stage)
    _, on0 = component(z_start); zbest = np.zeros(NL); zbest[on0] = 1.0
    best = RISK[on0].sum()
    seed = np.full(NL, 0.5)
    dc_order, ac_order = [], []
    cnt = dict(trials=0, same=0, worse=0, topo=0, dc_base=0, dc_cont=0, ac_fail=0, accepted=0)
    nlocal = 0; last_stat = time.time()
    sfx = '' if not (args.pipeline or args.skip_p0) else '_p%d' % stage
    statpath = os.path.join(args.out, 'stats_inst%d_w%d%s.csv' % (args.inst, w, sfx))
    while time.time() < t_end:
        cnt['trials'] += 1
        if args.share and shared['stage%d' % stage][0] < best - 1e-9:
            with lock:
                best, zb = shared['stage%d' % stage]; zbest = np.frombuffer(zb, dtype=float).copy()
        r0, r1 = rng.random(NL), rng.random(NL)
        z = np.where(seed * r0 < (1 - seed) * (1 - r1), 0.0, 1.0)
        vbus, on = component(z)
        zc = np.zeros(NL); zc[on] = 1.0
        if np.array_equal(zc, zbest):
            cnt['same'] += 1; nlocal += 1
            rmsd = math.sqrt(np.mean((seed - 0.5) ** 2))
            if rng.random() < min(1.0, nlocal / 20) * rmsd:
                seed = np.full(NL, 0.5); nlocal = 0
                continue
        else:
            nlocal = 0
            risk = RISK[on].sum()
            if risk >= best - 1e-9:
                cnt['worse'] += 1
            elif has_contingency_bridge(on):
                cnt['topo'] += 1
            else:
                ok, why = dc_check(vbus, on, dc_order)
                if not ok:
                    cnt[why] += 1
                else:
                    nst = 0
                    if checker is not None:
                        ok, nst = ac_check(checker, vbus, on, ac_order)
                    if not ok:
                        cnt['ac_fail'] += 1
                    else:
                        cnt['accepted'] += 1
                        best = risk; zbest = zc
                        save(zbest, w, sfx)
                        if args.share:
                            with lock:
                                if risk < shared['stage%d' % stage][0]:
                                    shared['stage%d' % stage] = (risk, zc.tobytes())
                        with lock:
                            with open(logpath, 'a') as f:
                                f.write('%.1f,%d,%d,%d,%.1f,%d,%d,%d\n' % (time.time() - t0, w, stage, cnt['trials'], risk, len(vbus), len(on), nst))
        rmsd = math.sqrt(np.mean((seed - 0.5) ** 2))
        alpha = 1.0 / (1.0 + math.exp(4 * rmsd))
        seed = (1 - alpha) * seed + alpha * zbest
        if time.time() - last_stat > 600:
            pd.DataFrame([dict(time=time.time() - t0, best=best, **cnt)]).to_csv(statpath, index=False); last_stat = time.time()
    pd.DataFrame([dict(time=time.time() - t0, best=best, **cnt)]).to_csv(statpath, index=False)
    return zbest


def make_checker(kind):
    if kind == 'opf':
        return OPFChecker()
    from ac_check import ACChecker
    return ACChecker(limits=args.limits)


def worker(w, t0, logpath, lock, shared):
    if not args.pipeline and not args.skip_p0:
        search(w, load_start(w), None if args.no_ac else make_checker(args.criterion), t0 + args.total, 0,
               t0, logpath, lock, shared)
        return
    # AC Phase 0: DC ARR phase 2 from the start network (DC check only)
    if args.skip_p0:
        z0 = load_start(w)
    else:
        z0 = search(w, load_start(w), None, t0 + args.pipeline, 0, t0, logpath, lock, shared)
    # AC Phase 1: repair this worker's own Phase 0 network
    import repair_ac
    repair_ac.init(args.inst)
    rlog = open(os.path.join(args.out, 'repair_inst%d_w%d.log' % (args.inst, w)), 'w')
    z1, ok, info = repair_ac.repair(z0, log=lambda s: (rlog.write(s + '\n'), rlog.flush()))
    rlog.close()
    _, on1 = component(z1)
    save(z1, w, '_p1')
    with lock:
        with open(logpath, 'a') as f:
            f.write('%.1f,%d,1,0,%.1f,%d,%d,%d\n' % (time.time() - t0, w, RISK[on1].sum(), info['buses'], len(on1), int(ok)))
    if not ok:
        return
    # AC Phase 2: ARR phase 2 from the repaired network, DC check then AC-OPF check
    search(w, z1, make_checker('opf'), t0 + args.total, 2, t0, logpath, lock, shared)


if __name__ == '__main__':
    os.makedirs(args.out, exist_ok=True)
    logpath = os.path.join(args.out, 'log_arr_ac_inst%d.csv' % args.inst)
    _, on0 = component(load_start())
    with open(logpath, 'w') as f:
        f.write('time,worker,stage,trial,risk,buses,lines,ac_states\n')
        f.write('0,-1,0,0,%.1f,%d,%d,0\n' % (RISK[on0].sum(), len(component(load_start())[0]), len(on0)))
    print('inst %d: Dmin %.1f MW, start %s risk %.0f, %d workers, %.0f s, AC check %s'
          % (args.inst, DMIN, args.start, RISK[on0].sum(), args.workers, args.total,
             'repair of each worker start + opf' if args.skip_p0 else
             ('pipeline: phase 0 %.0f s, then repair + opf' % args.pipeline) if args.pipeline else
             ('off' if args.no_ac else args.criterion)), flush=True)
    mgr = mp.Manager(); lock = mgr.Lock(); shared = mgr.dict()
    z0 = np.zeros(NL); z0[on0] = 1.0
    for st in (0, 2):
        shared['stage%d' % st] = (np.inf if st else RISK[on0].sum(), z0.tobytes())
    t0 = time.time()
    ps = [mp.Process(target=worker, args=(w, t0, logpath, lock, shared)) for w in range(args.workers)]
    for p in ps: p.start()
    for p in ps: p.join()
    lg = pd.read_csv(logpath)
    print('done: best risk %.0f (start %.0f), %d acceptances, %.0f s'
          % (lg.risk.min(), lg.risk.iloc[0], (lg.worker >= 0).sum(), time.time() - t0), flush=True)
