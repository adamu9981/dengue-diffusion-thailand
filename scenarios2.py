import numpy as np, pandas as pd, json, sys
import os; _CORE_DIR=os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(_CORE_DIR,'model_core.py')).read())
th=np.load(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1] else load_theta('H0')   # "" = fitted H0
tag=sys.argv[2] if len(sys.argv)>2 else 'H0'
ubar=float(sys.argv[3]) if len(sys.argv)>3 else 0.05
W=int(sys.argv[4]) if len(sys.argv)>4 else 120
DH=float(sys.argv[5]) if len(sys.argv)>5 else 0.0
kb,rho,om,Rh=np.exp(th[:6]),np.exp(th[6:12]),np.exp(th[13]),np.exp(th[14])
nd_clock=phi.shape[1]
dates=pd.date_range('2003-01-01','2022-12-31')
day_of=lambda d:365*BY+(pd.Timestamp(d)-dates[0]).days
Y_=Y.astype(float);inc=Y_/P[:,None]*1e5
pol_years=range(2013,2023);w0=day_of('2013-01-01')
mstart=lambda y,m:day_of(f'{y}-{m:02d}-01')
def run(U):
    mon=fsim(kb,om,Rh,DH,0.5,np.zeros(n),Umat=U)
    rep=rho[:,None]*mon
    return rep[:,120:].sum(),rep[:,120:].sum(1),rep
base_tot,base_p,base_rep=run(np.zeros((n,nd_clock)))
budget=ubar*365*P.sum()   # person-days of control per year
def seasonal(U,y,start,weights):  # weights: per-patch share of national budget
    for i in range(n):
        if weights[i]>0:
            u=min(budget*weights[i]/(W*P[i]),1.0);U[i,start:start+W]=u
def yearround(U,weights):
    for i in range(n):
        if weights[i]>0:U[i,w0:]=min(budget*weights[i]/(365*P[i]),1.0)
popw=P/P.sum();burden=(Y_[:,:120].sum(1)/Y_[:,:120].sum());borderw=np.zeros(n);borderw[[3,4]]=P[[3,4]]/P[[3,4]].sum()   # burden: 2003-2012 shares (out of sample)
res={}
def record(name,U):
    tot,pp,_=run(U);eff=(U*P[:,None]).sum()
    res[name]=dict(reported=float(tot),averted_pct=float(100*(1-tot/base_tot)),averted_by_patch_pct=(100*(1-pp/base_p)).round(1).tolist(),effort_persondays=float(eff))
    print(f'{name:42s} averted {res[name]["averted_pct"]:6.2f}%  by patch {res[name]["averted_by_patch_pct"]}',flush=True)
# 1 year-round allocations
for nm,w in [('Year-round uniform',popw),('Year-round border-only',borderw),('Year-round burden-weighted',burden)]:
    U=np.zeros((n,nd_clock));yearround(U,w);record(nm,U)
# 2 calendar seasonal windows (national, population-weighted), start month sweep
for m in range(2,10):
    U=np.zeros((n,nd_clock))
    for y in pol_years: seasonal(U,y,mstart(y,m),popw)
    record(f'Calendar seasonal start {m:02d}/01',U)
# 3 surveillance-triggered (observed monthly data), start the 1st of month after crossing
def trigger_starts(series_inc,thr):
    st={}
    for y in pol_years:
        yi=y-2003;row=series_inc[12*yi:12*yi+12]
        idx=[m for m in range(1,8) if row[m]>thr]   # Feb..Aug; otherwise start 1 Sept
        m=(idx[0]+1) if idx else 8
        st[y]=mstart(y,min(m+1,12))
    return st
nat_inc=(Y_[[0,1,2,4,5]].sum(0))/P[[0,1,2,4,5]].sum()*1e5
bord_inc=inc[3];cent_inc=inc[1]
for lab,ser in [('national (rest)',nat_inc),('NE-Laos border',bord_inc),('Central',cent_inc)]:
    thr=ser[:120].mean()   # threshold from 2003-2012 only (out of sample)
    st=trigger_starts(ser,thr)
    U=np.zeros((n,nd_clock))
    for y in pol_years: seasonal(U,y,st[y],popw)
    record(f'Triggered by {lab}',U)
    res[f'Triggered by {lab}']['start_month_by_year']={y:int(pd.Timestamp(dates[0]+pd.Timedelta(days=st[y]-365*BY)).month) for y in pol_years}
# 4 seasonal border-only (calendar May) and seasonal burden-weighted (May)
for nm,w in [('Seasonal May, border-only',borderw),('Seasonal May, burden-weighted',burden)]:
    U=np.zeros((n,nd_clock))
    for y in pol_years: seasonal(U,y,mstart(y,5),w)
    record(nm,U)
import os;json.dump(dict(model=tag,ubar=ubar,W=W,baseline_reported=float(base_tot),scenarios=res),open(os.path.join(_CORE_DIR,f'scenarios_{tag}_u{ubar}_W{W}_Dh{DH}.json'),'w'),indent=1)
