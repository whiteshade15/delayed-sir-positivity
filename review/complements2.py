"""Corrige : S(0)<=1 petit ou S(0)>1 (perte possible si I0 fixe) ; R0=2 a I->0 ; equivalent de R_*-2."""
import numpy as np
from dde import sim
from R_etoile import vals,crit
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(0)
for lo,hi,rm in ((-2,0,3),(0,.5,3),(0,.5,.5)):
    w=(9,)
    for _ in range(6000):
        rho=.6+10**rng.uniform(-1,rm);R0=.95*(2-1/rho);tau=10**rng.uniform(-1,1.5);S0=10**rng.uniform(lo,hi)
        m=sim(1/rho,1,R0,tau,np.full(201,S0*1e-9),S0,1e-9,int(min(3000,max(400,3*rho)/tau)))[0]/min(S0,1)
        w=min(w,(m,rho,R0,tau,S0))
    print(f'S0 dans 10^[{lo},{hi}], rho<=~{10**rm:.0f}, I0=1e-9 : pire minS/min(S0,1)={w[0]:.4f} (rho={w[1]:.3g} R0={w[2]:.3g} tau={w[3]:.3g} S0={w[4]:.3g})')
print('contre-exemple S0>1 : (rho,R0,tau,S0,I0), min S ; puis meme cas I0=1e-300')
rho,R0,tau,S0=30,1.8,5.,3.
for I0 in (1e-3,1e-9,1e-40,1e-200): print('  ',I0,sim(1/rho,1,R0,tau,np.full(401,S0*I0),S0,I0,600)[0])
for rho in (100,1e3,1e4,1e5):
    m=min((vals(rho,2.0,t,400)[0],t) for t in np.logspace(-.5,3,40)); 
    o=minimize_scalar(lambda x:crit(rho,np.exp(x),400),bounds=(np.log(.35*rho**.5),np.log(1.2*rho**.5)),method='bounded',options=dict(xatol=1e-2))
    print(f'rho={rho:g}: R0=2, I->0, min_tau min S={m[0]:.4f} (>0 => R_*>2) ; R_*={o.fun:.4f}, (R_*-2)sqrt(rho)={(o.fun-2)*rho**.5:.2f}',flush=True)
