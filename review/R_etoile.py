"""R_*(rho) sur la variete instable de l'equilibre sans maladie (I->0, S=Lambda/a) : min sur tau du R0 critique ;
   + theoreme C, + cas Ebola/COVID du papier, + histoires admissibles au sens du theoreme 2 du papier."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from dde import sim
def vals(rho,R0,tau,n,A=1e-5):   # b=1, a=1/rho ; mode propre dominant e^{rt}
    a=1/rho; r=brentq(lambda r:r+1-R0*np.exp(-r*tau),-1,R0)
    t=np.linspace(-tau,0,n+1); I=A*np.exp(r*t); S=1-(r+1)/(r+a)*A*np.exp(r*t)
    T=np.log(1/A)/r+25*max(tau,1)+(60 if rho<20 else 100)
    return sim(a,1.,R0,tau,S*I,S[-1],I[-1],int(T/tau)+2)
def crit(rho,tau,n=600):
    f=lambda R:vals(rho,R,tau,n)[0]
    if f(4.6)>0: return 9.
    return brentq(f,1.5,4.6,xtol=1e-4) if f(1.5)>0 else 0
if __name__=='__main__':
    for rho in (1,1.2,2,5,10,30,100,1000):
        g=np.logspace(-1.5,1.7,17); c=[crit(rho,t,300) for t in g]; i=int(np.argmin(c)); lo,hi=np.log(g[max(i-1,0)]),np.log(g[min(i+1,16)])
        o=minimize_scalar(lambda x:crit(rho,np.exp(x)),bounds=(lo,hi),method='bounded',options=dict(xatol=3e-3))
        r=max(rho,1/rho); h=(1+r)**(1+1/r)/r; t=np.exp(o.x)
        print(f'rho={rho}: R_*~{o.fun:.4f} (n double {crit(rho,t,1200):.4f}) tau*b={t:.3f}, garanti max(h,2-1/rho)={max(h,2-1/rho):.3f}',flush=True)
