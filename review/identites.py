import sympy as sp
t=sp.symbols('t'); a,b,rho,R0,e=sp.symbols('a b rho R0 e',positive=True)
S,I,p,v,x,y=[sp.Function(n)(t) for n in ('S','I','p','v','x','y')]; w=sp.exp(a*t)
# section 4 : derivee en T des deux membres, p quelconque
F=-w*(S+I)**2/2
rhs=a*w*(S-S**2/2+I-(b/a-sp.Rational(1,2))*I**2)+sp.diff(F,t)
rhs=rhs.subs({sp.diff(S,t):a*(1-S)-p,sp.diff(I,t):p-b*I})
print('identite E (derivee):',sp.simplify(rhs-b*w*S*I),' a=0:',sp.simplify((rhs-b*w*S*I).subs(a,0)) )
print('valeur en T=0 : -(S0+eps)^2/2+(S0+eps)^2/2=0')
r=rho/(2*rho-1); print('c:',sp.simplify(sp.Rational(1,2)+1/(4*rho-2)-r))
# lemme A
r=sp.symbols('r',positive=True); z,Y,V=sp.symbols('z Y V',positive=True)
bb=r*a; zp=a*(1-V)-a*z; yp=bb*(V-Y); D=1-Y-z**r
print('A b>=a:',sp.simplify(-yp-r*z**(r-1)*zp+bb*D-bb*(1-V)*(1-z**(r-1))))
aa=r*b; X=sp.symbols('X',positive=True); D=X-Y**r
print('A b<a :',sp.simplify(aa*(V-X)-r*Y**(r-1)*b*(V-Y)+aa*D-aa*V*(1-Y**(r-1))))
zs=(1+r)**(-1/r); print('M*h-1:',sp.simplify(sp.expand_power_base(zs*(1-1/(1+r))*(1+r)**(1+1/r)/r)-1))
print('dlog:',sp.simplify(sp.diff((1+1/r)*sp.log(1+r),r)-(1/r-sp.log(1+r)/r**2)))
# C : racines de 1-L=R0 c+R0(1-L^2)/2
L,c=sp.symbols('L c'); print('racines L, c=0:',sp.solve(1-L-R0*(1-L**2)/2,L))
