import re, numpy as np
def load_m(path):
    s=open(path).read()
    out={}
    out['baseMVA']=float(re.search(r'mpc\.baseMVA\s*=\s*([\d.]+)',s).group(1))
    for key in ['bus','gen','branch','gencost']:
        m=re.search(r'mpc\.%s\s*=\s*\[(.*?)\];'%key,s,re.S)
        rows=[]
        for line in m.group(1).split('\n'):
            line=line.split('%')[0].strip().rstrip(';').strip()
            if line: rows.append([float(x) for x in line.split()])
        out[key]=np.array(rows)
    return out
