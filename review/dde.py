import ctypes as C, numpy as np, os, subprocess, tempfile
_h=os.path.dirname(os.path.abspath(__file__)); _so=os.path.join(tempfile.mkdtemp(),'dde.so')
subprocess.check_call(['gcc','-O3','-shared','-fPIC','-o',_so,os.path.join(_h,'dde.c'),'-lm'])
_l=C.CDLL(_so); _d=C.c_double; _p=C.POINTER(_d)
_l.sim.restype=_d; _l.sim.argtypes=[_d]*4+[C.c_int]*2+[_p,_d,_d,_p,_p,_p]
def sim(a,b,R0,tau,q,S0,I0,K):
    q=np.ascontiguousarray(q,float); u,t,s=_d(),_d(),_d()
    m=_l.sim(a,b,R0,tau,len(q)-1,K,q.ctypes.data_as(_p),S0,I0,C.byref(u),C.byref(t),C.byref(s))
    return m,u.value,t.value,s.value
