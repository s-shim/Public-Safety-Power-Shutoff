"""Progress of the AC pipeline jobs:  python status_pipeline.py [inst ...]"""
import sys, glob, os, pandas as pd
insts = [int(x) for x in sys.argv[1:]] or [4, 6, 3]
for k in insts:
    f = 'results_pipeline/inst%d/log_arr_ac_inst%d.csv' % (k, k)
    if not os.path.exists(f):
        print('inst%d: no log' % k); continue
    d = pd.read_csv(f); w = d[d.worker >= 0]
    print('inst%d: %.1f h, start risk %.0f' % (k, d.time.max() / 3600, d.risk.iloc[0]))
    for st, name in ((0, 'Phase 0 (DC)'), (1, 'Phase 1 (repair)'), (2, 'Phase 2 (AC)')):
        x = w[w.stage == st]
        if len(x) == 0:
            continue
        last = x.groupby('worker').risk.last()
        extra = ''
        if st == 1:
            extra = ', repaired OK %d/%d' % (int(x.ac_states.sum()), len(x))
        print('   %-17s workers %2d, best %.0f, median %.0f, worst %.0f%s'
              % (name, last.size, last.min(), last.median(), last.max(), extra))
