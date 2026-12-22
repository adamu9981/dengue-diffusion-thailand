"""Python model core used by scenarios2.py, concentrate.py, coupling_sens.py and
sensitivity/sens.py.  Loads the six-patch data from this folder, builds the
climate-driven entomology and provides the fast semi-implicit simulator fsim()
(numba).  Requires numpy, pandas, scipy and numba.

Use from a script in this folder or a subfolder:
    import os; _CORE_DIR = <folder holding model_core.py and the data>
    exec(open(os.path.join(_CORE_DIR, 'model_core.py')).read())
"""
import numpy as np, pandas as pd
from scipy.integrate import solve_ivp
import os
D=os.path.join(_CORE_DIR,'')   # set by the calling script: folder holding the data and this file
M=pd.read_csv(D+'patch_monthly_2003_2022.csv').sort_values(['Year','Month','patch'])
info=pd.read_csv(D+'patch_info.csv');n=6;nm=240
R=lambda v:M[v].values.reshape(nm,n).T
Y=R('cases');Tm,Rm,Hm=R('T'),R('rain_mm_day'),R('RH')
days=pd.date_range('2003-01-01','2022-12-31');nd=len(days)
ms=pd.date_range('2003-01-01',periods=nm,freq='MS');dim=ms.days_in_month.values
tmid=(ms-days[0]).days.values+dim/2;td=np.arange(nd)
ip=lambda X:np.array([np.interp(td,tmid,x) for x in X])
T,Rr,H=ip(Tm),np.maximum(ip(Rm),0),np.clip(ip(Hm),0,100)
doy=np.minimum(days.dayofyear.values,365)
clim=lambda X:np.stack([X[:,doy==k].mean(1) for k in range(1,366)],1)
BY=5
T=np.hstack([np.tile(clim(T),BY),T,T[:,-2:]]);Rr=np.hstack([np.tile(clim(Rr),BY),Rr,Rr[:,-2:]]);H=np.hstack([np.tile(clim(H),BY),H,H[:,-2:]])
edges=365*BY+np.concatenate([(ms-days[0]).days.values,[nd]])
P=info.mean_pop.values;lat,lon=info.lat.values,info.lon.values
def hav(a1,o1,a2,o2):
    a1,o1,a2,o2=map(np.radians,(a1,o1,a2,o2));h=np.sin((a2-a1)/2)**2+np.cos(a1)*np.cos(a2)*np.sin((o2-o1)/2)**2;return 2*6371*np.arcsin(np.sqrt(h))
ell=np.array([[hav(lat[i],lon[i],lat[j],lon[j]) for j in range(n)] for i in range(n)])
def gravity(th=2.0):
    m=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            if i!=j:m[i,j]=P[j]*ell[i,j]**(-th)
    m/=m.sum(1).max();return np.diag(m.sum(1))-m.T
L=gravity()
poly=lambda cs,X:sum(b*X**i for i,b in enumerate(cs))
Cc={'phi':[-5.4,1.8,-2.124e-1,1.015e-2,-1.515e-4],'da':[2.130,-3.797e-1,2.457e-2,-6.778e-4,6.794e-6],
'dm':[8.692e-1,-1.590e-1,1.116e-2,-3.408e-4,3.809e-6],'a2':[1.310e-1,-5.723e-2,1.164e-2,-1.341e-3,8.723e-5,-3.017e-6,5.153e-8,-3.420e-10]}
def ento(kbar,T=T,R=Rr,H=H,Kmode='water',k0=0.2):
    Tc=np.clip(T,15,35)
    phi=np.maximum(poly(Cc['phi'],Tc),0.1);dm=np.maximum(poly(Cc['dm'],Tc),0.01)
    Rn=(R-R.min(1,keepdims=True))/(R.max(1,keepdims=True)-R.min(1,keepdims=True))
    a2=0.5*(np.maximum(poly(Cc['a2'],Tc),0.01)+(0.05+0.07*Rn));da=0.5*(np.maximum(poly(Cc['da'],Tc),0.01)+(0.02+0.08*Rn**2))
    W=np.zeros_like(R);W[:,0]=12
    for k in range(R.shape[1]-1):
        E=6e-5*(25+T[:,k])**2*(100-H[:,k]);W[:,k+1]=np.clip(W[:,k]+R[:,k]-E,0,24)
    K=kbar[:,None]*P[:,None]*(k0+(1-k0)*W/24)
    return dict(phi=phi,dm=dm,a2=a2,da=da,K=K,W=W)
p=dict(a=0.5,bh=0.35,psi=0.5,eps=0.6,sig=0.5,muh=1/(76*365),gam=1/5,delta=1e-5,c=0.3)
def simulate(kbar,Dh=0.0,kap=0.5,eta=np.zeros(n),E=None,Jfun=None,s0=0.2):
    E=E or ento(kbar)
    def itp(X,t):
        k=min(int(t),X.shape[1]-2);f=t-k;return X[:,k]*(1-f)+X[:,k+1]*f
    def rhs(t,x):
        x=np.maximum(x,0);S,I,Rh,A,Sm,Im,Z=x.reshape(7,n);N=S+I+Rh
        ph,a2,da,dm,K=[itp(E[k],t) for k in ('phi','a2','da','dm','K')]
        J=Jfun(t) if Jfun else 0.5e-4*(1+np.cos(2*np.pi*(t-170)/365))/2
        lh=p['a']*p['bh']*Im/N+eta*J;lm=p['a']*p['psi']*I/N
        dS=p['muh']*P-lh*S-p['muh']*S-Dh*(L@S);dI=lh*S-(p['gam']+p['delta']+p['muh'])*I-kap*Dh*(L@I);dR=p['gam']*I-p['muh']*Rh-Dh*(L@Rh)
        dA=p['eps']*ph*(1-A/K)*(Sm+Im)-(a2+da)*A;dSm=p['sig']*a2*A-lm*Sm-dm*Sm;dIm=lm*Sm-dm*Im
        return np.concatenate([dS,dI,dR,dA,dSm,dIm,lh*S])
    x0=np.concatenate([s0*P,1e-5*P,(1-s0-1e-5)*P,0.5*E['K'][:,0],P,1e-4*P,np.zeros(n)])
    s=solve_ivp(rhs,[0,edges[-1]],x0,t_eval=np.arange(edges[-1]+1),method='LSODA',rtol=1e-6,atol=1e-3)
    return s,E
def phase(Y):
    M=Y.shape[1];ang=2*np.pi*(np.arange(M)%12)/12;z=(Y*np.exp(1j*ang)).sum(1);return (np.angle(z)%(2*np.pi))/(2*np.pi)*12+1

import itertools,time,sys
def ante(R,w=14):
    c=np.cumsum(R,1);out=R.copy();out[:,w:]=(c[:,w:]-c[:,:-w])/w;return out
def a_T(T): T=np.clip(T,13.4,40.0);return np.maximum(2.02e-4*T*(T-13.35)*np.sqrt(40.08-T),0.01)
def pdr_T(T): T=np.clip(T,10.4,43.0);return np.maximum(1.09e-4*T*(T-10.39)*np.sqrt(43.05-T),0.01)
aT=a_T(T);pT=pdr_T(T)
Tc=np.clip(T,15,35)
phi=np.maximum(poly(Cc['phi'],Tc),0.1);dm=np.maximum(poly(Cc['dm'],Tc),0.01)
a2=np.maximum(poly(Cc['a2'],Tc),0.01);da=np.maximum(poly(Cc['da'],Tc),0.01)
def habitat(kind,w,Rhalf):
    Ra=ante(Rr,w)
    if kind=='sat': g=Ra/(Ra+Rhalf)
    else: g=Ra/Ra.max(1,keepdims=True)
    return g

import numba as nb
mt=m_=None
# mobility matrix m (for gains) from L: L = diag(sum_j m_ij) - m^T
mmat=np.diag(np.diag(L))-L.T  # recovers m (off-diagonals)
np.fill_diagonal(mmat,0)
@nb.njit
def run_fast(kbar,om,Rhalf,Dh,kap,eta,Jmat,Umat,cU,phi,a2,da,dm,aT,pT,Rbar,P,mm,edges,k0,s0,bh,psi,eps_,sig,muh,gam,dt):
    n=P.shape[0];nt=phi.shape[1]
    S=s0*P.copy();I=1e-5*P.copy();R=P-S-I
    K0=kbar*P*(k0+(1-k0)*Rbar[:,0]/(Rbar[:,0]+Rhalf))
    A=0.5*K0;Sm=P.copy();Em=np.zeros(n);Im=1e-4*P;Z=np.zeros(n)
    out=np.zeros((n,edges.shape[0]))
    steps=int(1/dt);ei=0
    out_rate=np.zeros(n)
    for i in range(n):
        s=0.
        for j in range(n): s+=mm[i,j]
        out_rate[i]=s
    tend=edges[-1]
    for day in range(tend+1):
        if ei<edges.shape[0] and edges[ei]==day:
            out[:,ei]=Z;ei+=1
        if day==tend: break
        for st in range(steps):
            f=st*dt;k=day
            for i in range(n):
                ph=phi[i,k]*(1-f)+phi[i,k+1]*f;a2_=a2[i,k]*(1-f)+a2[i,k+1]*f;da_=da[i,k]*(1-f)+da[i,k+1]*f
                dm_=dm[i,k]*(1-f)+dm[i,k+1]*f;a=aT[i,k]*(1-f)+aT[i,k+1]*f;pd=pT[i,k]*(1-f)+pT[i,k+1]*f
                Rb=Rbar[i,k]*(1-f)+Rbar[i,k+1]*f
                K=kbar[i]*P[i]*(k0+(1-k0)*Rb/(Rb+Rhalf))
                N=S[i]+I[i]+R[i]
                t=day+f
                J=Jmat[i,day]
                lh=a*bh*Im[i]/N+eta[i]*J;lm=a*psi*I[i]/N
                gS=0.;gI=0.;gR=0.
                for j in range(n):
                    gS+=Dh*mm[j,i]*S[j];gI+=kap*Dh*mm[j,i]*I[j];gR+=Dh*mm[j,i]*R[j]
                newinf=lh*S[i]
                Snew=(S[i]+dt*(muh*P[i]+om*R[i]+gS))/(1+dt*(lh+muh+Dh*out_rate[i]))
                Inew=(I[i]+dt*(newinf+gI))/(1+dt*(gam+muh+kap*Dh*out_rate[i]))
                Rnew=(R[i]+dt*(gam*I[i]+gR))/(1+dt*(muh+om+Dh*out_rate[i]))
                M=Sm[i]+Em[i]+Im[i]
                cu=cU*Umat[i,day]
                Anew=(A[i]+dt*eps_*ph*M)/(1+dt*(eps_*ph*M/K+a2_+da_+cu))
                Smn=(Sm[i]+dt*sig*a2_*A[i])/(1+dt*(lm+dm_+cu))
                Emn=(Em[i]+dt*lm*Sm[i])/(1+dt*(pd+dm_+cu))
                Imn=(Im[i]+dt*pd*Em[i])/(1+dt*(dm_+cu))
                Z[i]+=dt*newinf
                S[i]=Snew;I[i]=Inew;R[i]=Rnew;A[i]=Anew;Sm[i]=Smn;Em[i]=Emn;Im[i]=Imn
    return out
Rbar14=ante(Rr,14)
def fsim(kbar,om,Rhalf,Dh=0.,kap=0.5,eta=np.zeros(n),k0=0.1,s0=0.3,dt=0.25,Jmat=None,Umat=None,cU=0.3):
    if Jmat is None: Jmat=np.zeros((n,phi.shape[1]))
    if Umat is None: Umat=np.zeros((n,phi.shape[1]))
    o=run_fast(np.asarray(kbar,float),om,Rhalf,Dh,kap,np.asarray(eta,float),Jmat,Umat,cU,phi,a2,da,dm,aT,pT,Rbar14,P.astype(float),mmat,edges.astype(np.int64),k0,s0,p['bh'],p['psi'],p['eps'],p['sig'],p['muh'],p['gam'],dt)
    return np.diff(o,axis=1)

def load_theta(model='H0'):
    """Best-fit parameters (log scale) of 'H0', 'H2' or 'PL' from best_params.csv."""
    bp=pd.read_csv(os.path.join(D,'best_params.csv'))
    return bp[model].dropna().values.astype(float)
se_log=np.loadtxt(os.path.join(D,'se_log.csv'),delimiter=',')
