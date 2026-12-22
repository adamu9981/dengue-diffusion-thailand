import numpy as np, json, pandas as pd
import os; _CORE_DIR=os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(_CORE_DIR,'model_core.py')).read())
th=load_theta('H0')
kb,rho,om,Rh=np.exp(th[:6]),np.exp(th[6:12]),np.exp(th[13]),np.exp(th[14])
nd_clock=phi.shape[1];w0=365*BY+(pd.Timestamp('2013-01-01')-pd.Timestamp('2003-01-01')).days
budget=0.05*365*P.sum()
names=['North','Central','NE interior','NE-Laos border','East-Cambodia border','South']
popw=P/P.sum();burden=Y[:,:120].sum(1)/Y[:,:120].sum()   # 2003-2012 shares, as in scenario_core.m
allocs={'Uniform':popw,'Burden-weighted':burden,'Border-only':np.where(np.isin(np.arange(n),[3,4]),P,0)/P[[3,4]].sum(),
        'Central-only':np.eye(n)[1],'South-only':np.eye(n)[5]}
out={}
for Dh in [0.0,1e-3,1e-2,5e-2]:
    def run(U):
        mon=fsim(kb,om,Rh,Dh,0.5,np.zeros(n),Umat=U);rep=rho[:,None]*mon;return rep[:,120:].sum(),rep
    b0,brep=run(np.zeros((n,nd_clock)));out[Dh]={'baseline_phase':phase(brep).round(2).tolist()}
    for nm,w in allocs.items():
        U=np.zeros((n,nd_clock))
        for i in range(n):
            if w[i]>0:U[i,w0:]=min(budget*w[i]/(365*P[i]),1.0)
        t,_=run(U);out[Dh][nm]=float(100*(1-t/b0))
    print('Dh',Dh,{k:(round(v,1) if isinstance(v,float) else v) for k,v in out[Dh].items()},flush=True)
json.dump({str(k):v for k,v in out.items()},open(os.path.join(_CORE_DIR,'coupling_sensitivity.json'),'w'),indent=1)
