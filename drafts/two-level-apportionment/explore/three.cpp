#include "lib.h"
int main(int c,char**v){ Tree a={{157,1},{547,1},{1711,1},{801,1}},b={{256,1},{203,1},{17,1},{332,1}},d={{1761366,2316,1},{28751,2146,1},{825720,1712,1}};
 printf("check %d %d %d\n",dead(a,1<<30),dead(b,1<<30),dead(d,1<<30)); fflush(stdout);
 double T=atof(v[1]); srand(atoi(v[2])); time_t t0=time(0); ll n=0,f=0; int best=1<<30,bd=1<<30;
 while(time(0)-t0<T){ int D=(int)(1000*pow(300.,U())); double e1=pow(D,-(.5+.5*U()));
  // group1: big, fast, slow ; groups 2,3: big, medium
  double s=max(1.,D*pow(10.,-4.5+2.5*U())); double m3=s*pow(10.,.2+1.3*U()), m2=m3*pow(10.,-.3+1.2*U()), m1=m2*pow(10.,-.3+1.3*U());
  int S=(int)s,M3=(int)m3,M2=(int)m2,M1=(int)m1; int rem=D-S-M1-M2-M3; if(rem<D/2)continue; int x=1+R(rem-2),y=1+R(rem-2); if(x==y)continue; if(x>y)swap(x,y);
  Tree G={{x,M1,S},{y-x,M2},{rem-y,M3}}; n++; int r=dead(G,D); if(r){f++; if(r<best||D<bd){best=min(best,r);bd=min(bd,D);printf("D=%d dead=%d ",D,r);pr(G);printf("\n");fflush(stdout);}}}
 printf("tested %lld fail %lld\n",n,f);}
