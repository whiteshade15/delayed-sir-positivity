/* Integrateur independant : methode des pas, S'=a(1-S)-p, I'=p-bI, p(t)=b R0 S(t-tau)I(t-tau)
   (unites Lambda/a ; a=0 : S'=-p). Integration exacte en exponentielle, p lineaire par morceaux (ordre 2).
   q[0..n] = produit S*I sur l'histoire. Renvoie min S ; umax = max R0*b*S*I/a sur t>=0 ; tmin = t du min. */
#include <math.h>
#include <stdlib.h>
static void co(double k,double h,double*e,double*w0,double*w1){ /* int_0^h e^{-k(h-t)} (p0(1-t/h)+p1 t/h) dt */
  double z=k*h; *e=exp(-z);
  if(z<1e-3){*w0=h*(0.5-z/3+z*z/8);*w1=h*(0.5-z/6+z*z/24);}
  else{double f=-expm1(-z)/z; *w1=h*(1-f)/z; *w0=h*(f-*e)/z;}
}
double sim(double a,double b,double R0,double tau,int n,int K,const double*q0,double S0,double I0,double*umax,double*tmin,double*Send){
  double h=tau/n,ea,a0,a1,eb,b0,b1; co(a,h,&ea,&a0,&a1); co(b,h,&eb,&b0,&b1);
  double*q=malloc((n+1)*sizeof(double)); for(int j=0;j<=n;j++)q[j]=q0[j];
  double S=S0,I=I0,m=S0,um=0,tm=0; double g=b*R0, one=-expm1(-a*h);
  for(int k=0;k<K;k++){ double pold=g*q[0]; q[0]=S*I;
    for(int j=1;j<=n;j++){ double p=g*q[j];
      S=ea*S+one-(a0*pold+a1*p); I=eb*I+b0*pold+b1*p; q[j]=S*I; pold=p;
      if(S<m){m=S;tm=k*tau+j*h;} if(a>0&&g*q[j]/a>um)um=g*q[j]/a; }
    if(m<-1e-3||!(fabs(S)<1e6))break; }
  free(q); *umax=um; *tmin=tm; *Send=S; return m; }
