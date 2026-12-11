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
    for name, f, cond in (('AC Phase 0 24 h', 'results_pipeline/inst%d/log_arr_ac_inst%d.csv' % (k, k), 'stage == 0'),
                          ('AC Phase 0 48 h', 'results_p0_48h/inst%d/log_arr_ac_inst%d.csv' % (k, k), 'stage == 0')):
        if not os.path.exists(f):
            out.append('%s: no log' % name); continue
        d = pd.read_csv(f).query('worker >= 0 and ' + cond)
        last = d.groupby('worker').risk.min()
        out.append('%s: best %.0f, median %.0f, worst %.0f (%d workers)' % (name, last.min(), last.median(), last.max(), last.size))
    print('\n   '.join(out))
