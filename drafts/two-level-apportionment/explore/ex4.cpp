#include "lib.h"
int main(int c,char**v){ time_t t0=time(0); double T=atof(v[1]); ll n=0; for(int D=8;;D++){ for(int a=2;4*a<=D;a++)for(int b=a;a+3*b<=D;b++)for(int e=b;a+b+2*e<=D;e++){int f=D-a-b-e; Tree G={{a-1,1},{b-1,1},{e-1,1},{f-1,1}}; n++; int r=dead(G,D); if(r){printf("FAIL D=%d dead=%d ",D,r);pr(G);printf("\n");fflush(stdout);return 0;}}
  if(D%20==0||time(0)-t0>T){printf("D<=%d all feasible, %lld trees %lds\n",D,n,(long)(time(0)-t0));fflush(stdout);} if(time(0)-t0>T)break;} }
