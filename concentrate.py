import numpy as np, json
import os; _CORE_DIR=os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(_CORE_DIR,'model_core.py')).read())
th=load_theta('H0')
kb,rho,om,Rh=np.exp(th[:6]),np.exp(th[6:12]),np.exp(th[13]),np.exp(th[14])
import pandas as pd
nd_clock=phi.shape[1];w0=365*BY+(pd.Timestamp('2013-01-01')-pd.Timestamp('2003-01-01')).days
def run(U):
    mon=fsim(kb,om,Rh,0.,0.5,np.zeros(n),Umat=U);rep=rho[:,None]*mon;return rep[:,120:].sum(),rep[:,120:].sum(1)
b0,bp=run(np.zeros((n,nd_clock)));budget=0.05*365*P.sum()
names=['North','Central','NE interior','NE-Laos border','East-Cambodia border','South']
out={}
for grp in [[3,4],[0,5],[2,4],[0,3],[3],[4],[0],[5],[2],[1]]:
    U=np.zeros((n,nd_clock))
    for i in grp: U[i,w0:]=min(budget*(P[i]/P[grp].sum())/(365*P[i]),1.0)
    t,pp=run(U);lab='+'.join(names[i] for i in grp)
    out[lab]=dict(pop_M=float(P[grp].sum()/1e6),u=float(U[grp[0],w0]),averted_pct=float(100*(1-t/b0)),averted_by_patch=(100*(1-pp/bp)).round(1).tolist())
    print(f'{lab:40s} pop {P[grp].sum()/1e6:5.1f}M u={U[grp[0],w0]:.2f} averted {out[lab]["averted_pct"]:6.2f}%',flush=True)
json.dump(out,open(os.path.join(_CORE_DIR,'concentration_test.json'),'w'),indent=1)
