# S'=a(1-S)-p, I'=p-bI, p(t)=b R S(t-tau) I(t-tau); S in units of Lambda/mu_S; default history S=1, I=eps
import numpy as np
def minS(a,b,R,tau,eps,T,m=400,hist=None,stop=True):
    h=tau/m; n=int(np.ceil(T/tau)); 
    ea,eb=np.exp(-a*h),np.exp(-b*h)
    # exact integration for piecewise linear p
    def w(l):
        z=l*h
        if z<1e-5: A=h*(0.5-z/6*1.0+0*z); B=h*(0.5-z/3); return h/2-z*h/6, h/2-z*h/3
        i0=(1-np.exp(-z))/l; i1=(h-i0)/l/h   # weight of the right endpoint
        return i1,i0-i1
    a1,a0=w(a) if a>0 else (h/2,h/2); b1,b0=w(b)
    from scipy.signal import lfilter
    S=np.ones(m+1);I=np.full(m+1,eps)
    if hist is not None: S,I=hist
    mn=1e9;tm=0
    for k in range(n):
        p=b*R*S*I
        fs=a*(a1+a0)-(a1*p[1:]+a0*p[:-1]); fi=b1*p[1:]+b0*p[:-1]
        S2,_=lfilter([1],[1,-ea],fs,zi=[ea*S[-1]]); I2,_=lfilter([1],[1,-eb],fi,zi=[eb*I[-1]])
        S=np.concatenate([[S[-1]],S2]);I=np.concatenate([[I[-1]],I2])
        j=S.argmin()
        if S[j]<mn: mn=S[j];tm=(k+j/m)*tau
        if stop and mn<0: break
    return mn,tm
def crit(a,b,tau,eps,T,lo=1.01,hi=60,**k):
    for _ in range(22):
        c=(lo+hi)/2
        if minS(a,b,c,tau,eps,T,**k)[0]<0: hi=c
        else: lo=c
    return hi
