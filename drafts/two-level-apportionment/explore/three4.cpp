#include "lib.h"
int main(int c,char**v){ double T=atof(v[1]); srand(atoi(v[2])); time_t t0=time(0); ll n=0; int best=41490; int P[5]={30,1,7,1,0};
 while(time(0)-t0<T){ int S=1; int M3=1+(R(4)==0), M2=4+R(9), M1=20+R(50); int D=(int)(3000*pow(25.,U()));
  int rem=D-S-M1-M2-M3; int x,y; if(R(2)){x=1+R(rem-2);y=1+R(rem-2);} else {double a=.5+.1*(U()-.5)*2; x=(int)(rem*a); y=x+(int)(rem*.05*U())+1;} if(x>y)swap(x,y); if(x<1||y>=rem||x==y)continue;
  Tree G={{x,M1,S},{y-x,M2},{rem-y,M3}}; if(R(3)==0)swap(G[1][0],G[2][0]); n++; int r=dead(G,min(D,best-1)); if(r){best=r;printf("D=%d dead=%d ",D,r);pr(G);printf("\n");fflush(stdout);}}
 printf("tested %lld\n",n);}
