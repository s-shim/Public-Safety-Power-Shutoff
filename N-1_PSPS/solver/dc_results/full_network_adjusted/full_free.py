# Full network, model's demand definition: bus-wise served 0<=d_i<=dbar_i free, check max total served >= 0.9*sum(dbar)
import sys, numpy as np, pandas as pd
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
D='/home/claude/public-safety-power-shutoff/matpower/case1354pegase'
nodes=pd.read_csv(D+'/nodes_1354.csv'); lines=pd.read_csv(D+'/lines_1354_%s.csv'%sys.argv[1])
bus=list(nodes.Node); bi={b:k for k,b in enumerate(bus)}; dbar=nodes.Load.clip(lower=0).values; gmax=nodes.max_generation.values
gen=[k for k in range(len(bus)) if gmax[k]>0]; tot=dbar.sum(); target=0.9*tot
def maxserved(act,col):
    nb,nl,ng=len(bus),len(act),len(gen); nv=nb+nl+ng+nb; R=[];C=[];V=[];rhs=[]; r=0
    for k,(a,b,x) in enumerate(act[['Source','Target','Reactance']].values):
        R+=[r,r,r];C+=[nb+k,bi[a],bi[b]];V+=[x,-1,1];rhs.append(0);r+=1
    base=r
    for k,(a,b) in enumerate(act[['Source','Target']].values):
        R+=[base+bi[a],base+bi[b]];C+=[nb+k,nb+k];V+=[1,-1]
    for k,i in enumerate(gen): R.append(base+i);C.append(nb+nl+k);V.append(-1)
    for i in range(nb): R.append(base+i);C.append(nb+nl+ng+i);V.append(-1)
    rhs+=list(-dbar); r=base+nb; R.append(r);C.append(0);V.append(1);rhs.append(0);r+=1
    A=coo_matrix((V,(R,C)),shape=(r,nv)).tocsr(); lim=act[col].values
    bnd=[(None,None)]*nb+[(None,None) if c>=99999 else (-c,c) for c in lim]+[(0,gmax[i]) for i in gen]+[(0,dbar[i]) for i in range(nb)]
    c=np.zeros(nv); c[nb+nl+ng:]=1
    res=linprog(c,A_eq=A,b_eq=np.array(rhs),bounds=bnd,method='highs')
    return tot-res.fun if res.status==0 else float('nan')
b=maxserved(lines,'Normal Flow Limit (MW)')
cont=lines[lines['Vulnerable?']==1].Line.tolist(); out=[]
for l in cont: out.append((l,maxserved(lines[lines.Line!=l],'Emergency Flow Limit (MW)')))
df=pd.DataFrame(out,columns=['line','max_served']); df.to_csv('full_free_%s.csv'%sys.argv[1],index=False)
print(sys.argv[1],'total %.2f target %.2f base_max %.2f n_cont %d min_cont %.2f (line %s) n_below_target %d n_below_total %d'%(tot,target,b,len(df),df.max_served.min(),df.line[df.max_served.idxmin()],(df.max_served<target-1e-3).sum(),(df.max_served<tot-1e-3).sum()))
