#include "lib.h"
int main(int c,char**v){ double T=atof(v[1]); srand(atoi(v[2])); double lo=atof(v[3]),hi=atof(v[4]); time_t t0=time(0); ll n=0,f=0; int best=1<<30;
 while(time(0)-t0<T){ int D=(int)(lo*pow(hi/lo,U())); int S=1+R(3); int M3=max(1,(int)(S*(1.0+U()*1.2)+.5)), M2=(int)(S*(5+5*U())), M1=(int)(S*(30+40*U()));
  int rem=D-S-M1-M2-M3; if(rem<D/2)continue; int x=1+R(rem-2),y=1+R(rem-2); if(x==y)continue; if(x>y)swap(x,y);
  Tree G={{x,M1,S},{y-x,M2},{rem-y,M3}}; n++; int r=dead(G,(int)min(best-1.,.7*D/S)); if(r){f++; best=r;printf("D=%d dead=%d ",D,r);pr(G);printf("\n");fflush(stdout);}}
 printf("tested %lld fail %lld\n",n,f);}
