import numpy as np, pandapower as pp
def runpp_qlim(net, qmin, qmax, gidx, max_outer=15, **kw):
    """Newton-Raphson with manual PV->PQ switching. gidx: list of (table, element) per unit, qmin/qmax arrays.
    Units at a limit are replaced by fixed-Q static generators. Returns (ok, n_switched)."""
    # remove sgens added by an earlier call
    if 'qlim' in net.sgen.columns:
        net.sgen.drop(net.sgen.index[net.sgen['qlim'] == True], inplace=True)
    for (tab, e) in gidx:
        if tab == 'gen':
            net.gen.at[e, '_pv'] = True
    switched = set()
    for it in range(max_outer):
        try:
            pp.runpp(net, init='dc' if it == 0 else 'results', max_iteration=50, **kw)
        except Exception:
            try:
                pp.runpp(net, init='flat', max_iteration=50, **kw)
            except Exception:
                return False, len(switched)
        new = []
        for g, (tab, e) in enumerate(gidx):
            if tab != 'gen' or g in switched or not net.gen.at[e, 'in_service']:
                continue
            q = net.res_gen.q_mvar.at[e]
            if np.isfinite(qmax[g]) and q > qmax[g] + 1e-3: new.append((g, qmax[g]))
            elif np.isfinite(qmin[g]) and q < qmin[g] - 1e-3: new.append((g, qmin[g]))
        if not new:
            return True, len(switched)
        for g, ql in new:
            tab, e = gidx[g]
            p = net.res_gen.p_mw.at[e]
            net.gen.at[e, 'in_service'] = False
            idx = pp.create_sgen(net, net.gen.at[e, 'bus'], p_mw=p, q_mvar=ql)
            net.sgen.at[idx, 'qlim'] = True
            net.gen.at[e, '_switched'] = True
            switched.add(g)
    return False, len(switched)

def restore(net):
    if 'qlim' in net.sgen.columns:
        net.sgen.drop(net.sgen.index[net.sgen['qlim'] == True], inplace=True)
    if '_switched' in net.gen.columns:
        sw = net.gen['_switched'] == True
        net.gen.loc[sw, 'in_service'] = True
        net.gen.loc[sw, '_switched'] = False
