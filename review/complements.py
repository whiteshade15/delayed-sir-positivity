"""Validation de l'integrateur, A cible, B, C, section 7, cas du papier, extensions proposees."""
import numpy as np
from scipy.optimize import brentq
from dde import sim
from attaque_core import *
print('-- validation : a=1,b=2,R0=3,tau=1.3 vs solve_ivp')
from scipy.integrate import solve_ivp
def ref(a,b,R0,tau,S0,I0,K):
    sols=[]; y=[S0,I0]; m=S0
    for k in range(K):
        d=(lambda t:(S0,I0)) if k==0 else (lambda t,s=sols[-1]:s(t))
        s=solve_ivp(lambda t,y:(lambda p:[a*(1-y[0])-p,p-b*y[1]])(b*R0*np.prod(d(t-tau))),(k*tau,(k+1)*tau),y,rtol=1e-11,atol=1e-13,dense_output=True,method='DOP853')
        sols.append(s.sol); y=s.y[:,-1]; m=min(m,s.sol(np.linspace(k*tau,(k+1)*tau,2000))[0].min())
    return m,y[0]
r=ref(1,2,3,1.3,.9,.2,10); q=sim(1,2,3,1.3,np.full(2001,.18),.9,.2,10); print('   ref',r,' ici',(q[0],q[3]))
print('-- A cible : v=1 sur [-tau,0), s0=1, i0=1e-6 : umax a t in (0,tau] pour R0/h=0.999, 1.01')
for rho in (.1,.5,1,2,10,100):
    r=max(rho,1/rho);h=(1+r)**(1+1/r)/r;o=[]
    for f in (.999,1.01):
        R0=h*f; tau=12/min(1,rho); v=np.ones(20001); i0=1e-6; v[-1]=R0*i0
        o.append(sim(1,rho,R0,tau,v/(R0*rho),1.,i0/rho,1)[1])
    print(f'   rho={rho}: umax={o[0]:.5f} / {o[1]:.5f}')
print('-- B : histoire constante S=I=sqrt(L/2beta), min S sur [0,2tau] (a=1)')
for R0 in (4.05,5):
    for rho in (.2,1,20):
        S0=1/np.sqrt(2*R0*rho)*1.; o=[]   # beta L/a^2 = R0*rho ; S0=(L/a)/sqrt(2 R0 rho)
        for tau in (1,5,30,60): o.append(sim(1,rho,R0,tau/min(1,rho),np.full(20001,S0*S0),S0,S0,2)[0])
        print(f'   R0={R0} rho={rho} N/seuil={2*S0/(2/np.sqrt(R0*rho)):.3f} tau*min=1,5,30,60:',np.round(o,3))
print('-- C : rho0(c), histoire constante S=1, V=c, tau=1/sqrt(ab)')
def C(R0,c,rho,K=400,n=1500):
    a=rho**-.5;b=rho**.5; return sim(a,b,R0,1.,np.full(n+1,c/b),1.,c/b,K)[0]
for R0 in (2.,2.2,3.):
    for c in (.5,.1,.02,.001):
        o=[(g,C(R0,c,g)) for g in np.logspace(.2,7,35)]; k=next((g for g,m in o if m<0),None)
        print(f'   R0={R0} c={c}: premiere perte rho~{k and round(k,1)} ; min S a rho=1e7: {o[-1][1]:.4f}')
print('-- C avec histoire admissible au sens du theoreme 2 (N<2 sqrt(L/beta)) et I minuscule, a tau optimal')
for R0,rho in ((3.5,100),(2.5,100),(3.,30)):
    th=2/np.sqrt(R0*rho); S0=.9*th; I0=1e-6; best=min((sim(1/rho,1,R0,t,np.full(1001,S0*I0),S0,I0,int(3000/t))[0],t) for t in np.linspace(1,30,40))
    print(f'   R0={R0} rho={rho} S0={S0:.3f}: minS={best[0]:.4f} a tau*b={best[1]:.2f}')
print('-- papier : COVID (beta .4, b .1306, mu 3.3e-5) seuil tau ; Ebola tau<=30')
def pap(be,b,mu,tau,I0=1e-6): return sim(mu,b,be/b,tau,np.full(801,I0*(1-I0)),1-I0,I0,int(6000/tau))[0]
print('   COVID tau_c=',round(brentq(lambda t:pap(.4,.1306,3.3e-5,t),1,6,xtol=1e-3),3),'; th. D garantit tau<=',round(1/(3.3e-5+np.e*.4),3))
print('   Ebola min S pour tau=2,10,21,30,60:',[round(pap(.2,.1,2.7e-5,t),4) for t in (2,10,21,30,60)],'; th. E exige R0<',2-2.7e-5/.1,'; th. D tau<=',round(1/(2.7e-5+np.e*.2),3))
print('-- extension : R_*<=4 : R0=4.1, histoire constante S=1, I->petit choisi, tau grand')
for rho in (1,3,30):
    b=1.;a=1/rho;tau=60*rho;m=[]
    for ph in np.logspace(-4,-3.4,25): m.append(sim(a,b,4.1,tau,np.full(4001,ph*a/b),1.,ph*a/b,12)[0])
    print(f'   rho={rho}: min S={min(m):.4f} avec bI/Lambda<=4e-4')
print('-- S(0) quelconque, R0=0.95(2-1/rho), I0=1e-9 : min S / S(0)')
rng=np.random.default_rng(0); w=9
for _ in range(3000):
    rho=.6+10**rng.uniform(-1,3);R0=.95*(2-1/rho);tau=10**rng.uniform(-1,1.5);S0=10**rng.uniform(-2,.5)
    w=min(w,sim(1/rho,1,R0,tau,np.full(201,S0*1e-9),S0,1e-9,int(min(3000,400/tau)))[0]/min(S0,1))
print('   pire',round(w,4))
