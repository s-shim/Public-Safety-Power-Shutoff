"""AC Phase 0 after 24 h and 48 h (continuation) vs the paper's DC-ARR Phase 1 and Phase 2:
    python compare_p0.py [inst ...]"""
import sys, glob, os, pandas as pd
insts = [int(x) for x in sys.argv[1:]] or [4, 6, 3]
paper = '../solver/results_arr_k0/log_arr_n1354_inst%d_paper.csv'
for k in insts:
    out = ['inst%d' % k]
    p = pd.read_csv(paper % k); p = p[p.worker >= 0]
    first = p[p.phase == 2].groupby('worker').head(1)
    out.append('MILP %.0f | DC-ARR Phase 1 best %.0f (%d workers) | Phase 2 best %.0f'
               % (pd.read_csv(paper % k).risk.iloc[0], first.risk.min(), len(first), p[p.phase == 2].risk.min()))
    f24 = 'results_pipeline/inst%d/log_arr_ac_inst%d.csv' % (k, k)
    f48 = 'results_p0_48h/inst%d/log_arr_ac_inst%d.csv' % (k, k)
    if not os.path.exists(f24):
        out.append('AC Phase 0 24 h: no log'); print('\n   '.join(out)); continue
    d24 = pd.read_csv(f24).query('worker >= 0 and stage == 0').groupby('worker').risk.min()
    rows = [('AC Phase 0 24 h', d24)]
    if os.path.exists(f48):
        d = pd.read_csv(f48).query('worker >= 0').groupby('worker').risk.min()
        rows.append(('AC Phase 0 48 h', pd.concat([d24, d], axis=1).min(axis=1)))
    else:
        out.append('AC Phase 0 48 h: no log')
    for name, v in rows:
        out.append('%s: best %.0f, median %.0f, worst %.0f (%d workers)' % (name, v.min(), v.median(), v.max(), v.size))
    print('\n   '.join(out))
