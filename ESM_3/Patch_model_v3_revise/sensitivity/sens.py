import numpy as np, json, sys
from scipy.optimize import minimize
exec(open('fast4.py').read().split("if __name__")[0])
cfg=sys.argv[1]
Yy=Y.reshape(n,20,12).astype(float);lobs=np.log(Yy.mean(1));se_log=np.load('se_log.npy')
T0=np.load('cross_thetas.npy',allow_pickle=True).item()['H0']
Jm=np.zeros((n,9133))
if cfg.startswith('w'): wy=float(cfg[1:]);rlo=0.003
else: wy=None;rlo=float(cfg[1:])
b=[(np.log(0.05),np.log(50))]*6+[(np.log(rlo),np.log(0.2))]*6+[(np.log(1e-3),np.log(2)),(np.log(1/3650),np.log(2/365)),(np.log(0.1),np.log(20))]
if wy: b[13]=(np.log(1/(wy*365))-1e-9,np.log(1/(wy*365))+1e-9)
def nll(th):
    mon=fsim(np.exp(th[:6]),np.exp(th[13]),np.exp(th[14]),0.,0.5,np.zeros(n),Jmat=Jm)
    prof=np.exp(th[6:12])[:,None]*mon.reshape(n,20,12).mean(1)
    if not np.all(np.isfinite(prof)) or prof.min()<=0: return 1e9
    s2=se_log**2+np.exp(th[12])**2;r=lobs-np.log(prof);return 0.5*np.sum(r**2/s2+np.log(2*np.pi*s2))
lo=np.array([x[0] for x in b]);hi=np.array([x[1] for x in b])
rng=np.random.default_rng(3);best=None
starts=[np.clip(T0,lo,hi)]+[np.clip(np.r_[np.log(rng.uniform(1,20,6)),np.log(rng.uniform(max(rlo,0.002),0.02,6)),np.log(0.1),T0[13],np.log(rng.uniform(0.1,3))],lo,hi) for _ in range(5)]
for s in starts:
    x=s
    for _ in range(3):
        r=minimize(nll,x,method='Nelder-Mead',bounds=b,options=dict(maxiter=6000,maxfev=6000,xatol=1e-6,fatol=1e-5,adaptive=True));x=np.clip(r.x,lo,hi)
    r2=minimize(nll,x,method='L-BFGS-B',bounds=b);rr=r2 if r2.fun<r.fun else r
    print(cfg,round(rr.fun,3),flush=True)
    if best is None or rr.fun<best.fun: best=rr
th=best.x;mon=fsim(np.exp(th[:6]),np.exp(th[13]),np.exp(th[14]),0.,0.5,np.zeros(n),Jmat=Jm)
k=15-(1 if wy else 0)
out=dict(cfg=cfg,negLL=float(best.fun),AIC=float(2*k+2*best.fun),k=k,kbar=np.exp(th[:6]).round(2).tolist(),rho=np.exp(th[6:12]).round(4).tolist(),
  waning_years=float(1/np.exp(th[13])/365),Rhalf=float(np.exp(th[14])),phase=phase(mon).round(2).tolist(),
  inf_per100k_yr=(mon.reshape(n,20,12).sum(2).mean(1)/P*1e5).round(0).tolist())
print(json.dumps(out),flush=True);json.dump(out,open(f'sens_{cfg}.json','w'));np.save(f'sens_{cfg}_theta.npy',th)
