"""Recherche de contre-exemples a A, D, E par optimisation (evolution differentielle) a l'egalite des hypotheses."""
import numpy as np, sys, time
from scipy.optimize import differential_evolution as DE
from dde import sim
N=240; th=np.linspace(0,1,N+1); m=8; kn=np.linspace(0,1,m)
def prof(x): return np.interp(th,kn,x)        # profil lineaire par morceaux dans [0,1]
def K(tau,b,cap=120): return int(min(cap,max(12,60/(b*tau))))
def run(f,bd,seed,T):
    t0=time.time(); best=[9,None]
    def g(x):
        v=f(x)
        if v<best[0]: best[:]=[v,x.copy()]
        return v
    DE(g,bd,popsize=6,maxiter=10**6,seed=seed,tol=0,atol=0,polish=False,callback=lambda *a,**k:time.time()-t0>T)
    return best
# ---- A : a=1, b=rho ; hist v=R0 s i dans [0,1], v(0)=R0 s0 i0
def fA(rho,lam=1.0):
    r=max(rho,1/rho); h=(1+r)**(1+1/r)/r; M=1/h
    def f(x):
        R0=h*x[0]; B=lam*(1/R0-M)            # delta+i0(1+delta)=B
        d=B*x[1]; i0=(B-d)/(1+d); tau=10**x[2]; s0=1+d if d>0 else x[3]
        if x[1]<.02: s0=x[3]; i0=B
        if R0*s0*i0>1: return 5.
        v=prof(x[4:]); v[-1]=R0*s0*i0
        # sim : i=bI/Lambda => I(unites Lambda/a)=i/rho ; q=S I = v/(R0*rho)
        mn,um,_,_=sim(1.,rho,R0,tau,v/(R0*rho),s0,i0/rho,K(tau,min(1,rho)))
        f.um=max(f.um,um); return min(mn,1-um)
    f.um=0; return f,[(.05,.9999),(0,1),(-1.5,1.7),(.01,1)]+[(0,1)]*(m)
# ---- E : b=1,a=1/rho (ou 0)
def fE(R0,lam=1.0,a0=False):
    def f(x):
        rho=.5+10**x[0]; c=.5 if a0 else rho/(2*rho-1); B=1-c*R0
        if B<=0: return 5.
        B*=lam; w=np.array([x[1],x[2],x[3]]); w/=w.sum()+1e-12
        eta=B*w[0]; S0=1-B*w[1]; eps=-1+np.sqrt(1+2*B*w[2]/R0); tau=10**x[4]
        if S0<=0 or tau*R0*S0*eps>eta: return 5.
        q=prof(x[5:])*eta/(tau*R0); q[-1]=S0*eps
        return sim(0. if a0 else 1/rho,1.,R0,tau,q,S0,eps,K(tau,1.))[0]
    return f,[(-3,3),(1e-6,1),(0,1),(1e-6,1),(-2.5,2)]+[(0,1)]*m
# ---- D : b=1,a=1/rho
def fD(lam=1.0):
    def f(x):
        rho=10**x[0]; a=1/rho; R0=10**x[1]; Nb=max(1,1/rho)*10**x[2]
        S0=Nb*x[3]; I0=(Nb-S0)*x[4]; tau=lam/(a+np.e*R0*Nb)
        Sh=S0*prof(x[5:5+m]); Ih=(Nb-Sh)*prof(x[5+m:]); q=Sh*Ih; q[-1]=S0*I0
        return sim(a,1.,R0,tau,q,S0,I0,400)[0]/S0*1.0
    return f,[(-2,2),(-1,1.5),(0,1),(.05,.999),(1e-4,1)]+[(0,1)]*(2*m)
w=sys.argv[1]; T=float(sys.argv[2]) if len(sys.argv)>2 else 5
if w=='A':
    for rho in (.1,.5,1,2,5,30):
        for lam in (1.,1.15):
            f,b=fA(rho,lam); r=run(f,b,1,T); print(f'A rho={rho} lam={lam}: min(S,1-umax)={r[0]:.5f} umax={f.um:.5f} R0/h={r[1][0]:.3f} tau={10**r[1][2]:.2f}',flush=True)
if w=='E':
    for R0 in (.3,.9,1.3,1.6,1.9):
        for lam in (1.,1.1,1.5):
            f,b=fE(R0,lam); r=run(f,b,1,T); print(f'E R0={R0} lam={lam}: minS={r[0]:.5f} rho={.5+10**r[1][0]:.3g} tau={10**r[1][4]:.3g} parts={np.round(r[1][1:4]/r[1][1:4].sum(),3)}',flush=True)
    for R0 in (.9,1.6,1.9): 
        f,b=fE(R0,1.,True); r=run(f,b,1,T); print(f'E a=0 R0={R0} lam=1: minS={r[0]:.5f} tau={10**r[1][4]:.3g}',flush=True)
if w=='D':
    for lam in (1.,1.5,2.,2.5,3.): 
        f,b=fD(lam); r=run(f,b,1,T); print(f'D lam={lam}: minS/S0={r[0]:.5f} rho={10**r[1][0]:.3g} R0={10**r[1][1]:.3g} N={10**r[1][2]:.3g}',flush=True)
