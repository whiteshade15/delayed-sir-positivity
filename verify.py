# Numerical check (floating point, NOT a proof) of the statements of PROOF.md. Fixed seed, ~20 s.  python3 verify.py
import numpy as np
from sim import minS, crit
rng=np.random.default_rng(20261230); h=lambda r:(1+r)**(1+1/r)/r
def hist(m):                                    # random smooth positive history
    t=np.linspace(0,1,m+1); return np.exp(sum(rng.normal()*np.sin((k+1)*3*t+rng.uniform(0,6)) for k in range(3)))
# --- A: R0 just below the bound, varied histories with u<=1
bad=0;worst=9
for _ in range(400):
    a,b=1.,10**rng.uniform(-1.3,1.3); r=max(b,1/b); M=1/h(r); i0=10**rng.uniform(-4,-1)*M; R=.999/(M+i0); tau=10**rng.uniform(-1,1.3)/min(a,b)**.5
    m=600; s=hist(m); s/=s[-1]; s*=rng.uniform(.3,1); i=hist(m); i*=i0/i[-1]; u=R*s*i
    f=np.minimum(1,1/u); f[-1]=1; i=i*f          # u<=1 on the history
    mn,_=minS(a,b,R,tau,0,60*tau+20/min(a,b),m=m,hist=(s,i*a/b)); bad+=mn<=0; worst=min(worst,mn)
print("A: 400 draws, failures",bad,"min S",f"{worst:.2e}")
# --- E
bad=0;worst=9
for _ in range(400):
    b=1.;rho=10**rng.uniform(-.1,3);a=b/rho;c=rho/(2*rho-1);R=rng.uniform(.6,.995)/c;tau=10**rng.uniform(-1,2)
    g=1-R*c; eps=.9*g/(R*b*tau+R*1.5); mn,_=minS(a,b,R,tau,eps,min(100*tau+20*rho,1500*tau),m=max(300,int(8*b*tau))); bad+=mn<=0; worst=min(worst,mn)
print("E: 400 draws, failures",bad,"min S",f"{worst:.2e}")
# --- D (S in units Lambda/a=1, beta=bR)
bad=0
for _ in range(300):
    a=10**rng.uniform(-3,0);b=10**rng.uniform(-1,1);beta=10**rng.uniform(-1,2);eps=10**rng.uniform(-4,0);N=max(1+eps,a/min(a,b)); tau=1/(a+np.e*beta*N)
    bad+=minS(a,b,beta/b,tau,eps,min(1500*tau,50/a),m=100)[0]<=0
print("D: 300 draws, failures",bad)
# --- B: constant history u=1/2
for R in (4.05,4.5,6):
    a,b=1.,3.;S0=I0=(1/(2*b*R))**.5; m=2000; print("B: R0",R,"tau=60: min S on [0,2tau]",round(minS(a,b,R,60.,0,120,m=m,hist=(np.full(m+1,S0),np.full(m+1,I0)))[0],4),"limit 1-R0/4 =",1-R/4)
# --- C
for R in (2.0,2.1,3):
  for rho in (1e2,1e4,1e6):
    k=rho**.5; a,b=1/k,k; print("C: R0",R,"b/a",rho,"min S",f"{minS(a,b,R,1.,.02/k,60,m=int(max(400,10*k)))[0]:.4f}")
# --- identity
a,b,R,tau,eps=.3,1.1,2.,1.7,.05;m=20000;hh=tau/m;S=np.ones(m+1);I=np.full(m+1,eps);AS=[];AI=[]
for _ in range(5):
    p=b*R*S*I;s=[S[-1]];i=[I[-1]]
    for j in range(m):
        q=(p[j]+p[j+1])/2; s.append(1-q/a+(s[-1]-1+q/a)*np.exp(-a*hh)); i.append(q/b+(i[-1]-q/b)*np.exp(-b*hh))
    S,I=np.array(s),np.array(i);AS.append(S[:-1]);AI.append(I[:-1])
S=np.r_[np.concatenate(AS),S[-1]];I=np.r_[np.concatenate(AI),I[-1]];t=np.arange(len(S))*hh;w=np.exp(a*t);J=lambda f:np.trapezoid(f,dx=hh);rh=b/a
print("identity: residual",abs(b*J(w*S*I)-(a*J(w*(S-S**2/2+I-(rh-.5)*I**2))+(1+eps)**2/2-w[-1]*(S[-1]+I[-1])**2/2)))
# --- numerical critical value
print("no demography, critical R0 by b*tau:",{k:round(crit(0,k,1,1e-7/k,400,m=max(400,int(8*k))),3) for k in (.5,1,5,30,300)})
for rho in (1,2,10,100):
    best=min(crit(1/rho,1.,tb,1e-4/max(tb,1),min(60*max(tb,rho)+40*tb,400*tb),hi=8,m=max(200,int(6*tb))) for tb in np.geomspace(.5,300,14))
    print(f"b/a={rho}: guaranteed below {max(h(rho),2-1/rho):.3f}, loss observed from {best:.3f}, Altmann-Rupp at most {4/rho:.3f}")
