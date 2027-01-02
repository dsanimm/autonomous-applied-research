#include "lib.h"
// four groups {W-1,1}: every tree for D in a range with a pruned random/local search for smallest failing house size / D
int main(int c,char**v){ double T=atof(v[1]); srand(atoi(v[2])); int Dlo=atoi(v[3]),Dhi=atoi(v[4]); time_t t0=time(0); ll n=0,f=0; int best=358,bd=591;
 while(time(0)-t0<T){ int D=Dlo+R(Dhi-Dlo+1); int c3[3]; for(int i=0;i<3;i++)c3[i]=1+R(D-1); sort(c3,c3+3); int W[4]={c3[0],c3[1]-c3[0],c3[2]-c3[1],D-c3[2]}; if(*min_element(W,W+4)<2)continue;
  Tree G; for(int i=0;i<4;i++)G.push_back({W[i]-1,1}); n++; int r=dead(G,D*3/5); if(r){f++; if(r<best||D<bd){best=min(best,r);bd=min(bd,D);printf("D=%d dead=%d ",D,r);pr(G);printf("\n");fflush(stdout);}}}
 printf("D %d-%d tested %lld fail %lld\n",Dlo,Dhi,n,f);}
