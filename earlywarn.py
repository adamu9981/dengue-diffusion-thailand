import numpy as np, pandas as pd, json
from scipy.stats import spearmanr
import os; D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'')
names=['North','Central','NE interior','NE-Laos border','East-Cambodia border','South']
def analyse(Y,years,label):
    n,M=Y.shape;ny=M//12;Yy=Y.reshape(n,ny,12)
    nat_rest=Yy[[0,1,2,4,5]].sum(0)  # rest of country (excl NE-Laos border)
    def onset(x,q):  # month (1..12, interpolated) when cumulative share reaches q
        c=np.cumsum(x)/x.sum();k=np.argmax(c>=q);prev=c[k-1] if k>0 else 0
        return k+(q-prev)/(c[k]-prev)  # fractional month index (0=end of Jan start)
    res={}
    for q in (0.1,0.25,0.5):
        b=np.array([onset(Yy[3,y],q) for y in range(ny)]);r=np.array([onset(nat_rest[y],q) for y in range(ny)])
        c=np.array([onset(Yy[1,y],q) for y in range(ny)])
        res[f'q{int(q*100)}']=dict(border_minus_rest_mean_months=float((b-r).mean()),sd=float((b-r).std(ddof=1)),
            frac_years_border_earlier=float((b<r).mean()),border_minus_central_mean=float((b-c).mean()),frac_earlier_than_central=float((b<c).mean()))
    pb=Yy[3].argmax(1)+1;pr=nat_rest.argmax(1)+1
    res['peak_month']=dict(border_mean=float(pb.mean()),rest_mean=float(pr.mean()),frac_border_peak_earlier=float((pb<pr).mean()),frac_same=float((pb==pr).mean()))
    # predictive value: Jan-May early-season counts vs Jun-Dec national (excl border) total, as log anomalies
    la=lambda v:np.log(v)-np.log(v).mean()
    early_b=la(Yy[3,:,:5].sum(1));early_r=la(nat_rest[:,:5].sum(1));late=la(nat_rest[:,5:].sum(1))
    rb=spearmanr(early_b,late);rr=spearmanr(early_r,late)
    # leave-one-year-out prediction error: late ~ early_r  vs late ~ early_r + early_b
    def loo(X):
        err=[]
        for i in range(ny):
            m=np.ones(ny,bool);m[i]=False;A=np.c_[np.ones(m.sum()),X[m]];beta=np.linalg.lstsq(A,late[m],rcond=None)[0]
            err.append(late[i]-np.r_[1,X[i]]@beta)
        return float(np.sqrt(np.mean(np.square(err))))
    res['predict_JunDec_rest']=dict(spearman_border_JanMay=[float(rb.correlation),float(rb.pvalue)],spearman_rest_JanMay=[float(rr.correlation),float(rr.pvalue)],
        loo_rmse_null=float(np.sqrt(np.mean(np.square(late-late.mean()))*ny/(ny-1))),loo_rmse_rest_only=loo(early_r[:,None]),loo_rmse_border_only=loo(early_b[:,None]),loo_rmse_rest_plus_border=loo(np.c_[early_r,early_b]))
    res['years']=[int(years[0]),int(years[-1])]
    print(label,json.dumps(res,indent=1));return res
P=pd.read_csv(D+'patch_monthly_2003_2022.csv').sort_values(['Year','Month','patch'])
Y=P.cases.values.reshape(240,6).T.astype(float)
r1=analyse(Y,np.arange(2003,2023),'2003-2022')
G=pd.read_csv(D+'patch_monthly_cases_1982_2018_garcia.csv').sort_values(['Year','Month','patch'])
Yg=G.cases.values.reshape(-1,6).T.astype(float);yrs=np.sort(G.Year.unique())
r2=analyse(Yg,yrs,'1982-2018')
json.dump({'2003_2022':r1,'1982_2018':r2},open(D+'early_warning_observed.json','w'),indent=1)
