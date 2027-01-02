#include "lib.h"
// random {W-1,1} trees with m groups, each e=1 (or 1-2); report smallest failing house size
int main(int c,char**v){ double T=atof(v[1]); srand(atoi(v[2])); int m=atoi(v[3]); int Dlo=atoi(v[4]),Dmax=atoi(v[5]); time_t t0=time(0); ll n=0,f=0; int best=1<<30;
 while(time(0)-t0<T){ int D=Dlo+R(Dmax-Dlo); Tree G(m); vector<int> cut; for(int i=0;i<m-1;i++)cut.push_back(1+R(D-1)); cut.push_back(0);cut.push_back(D); sort(cut.begin(),cut.end()); bool ok=true;
  for(int i=0;i<m;i++){int W=cut[i+1]-cut[i]; int e=1; if(W<=e){ok=false;break;} G[i].push_back(W-e);G[i].push_back(e);} if(!ok)continue;
  n++; int r=dead(G,min(D,best-1)); if(r){f++; best=r;printf("D=%d dead=%d ",D,r);pr(G);printf("\n");fflush(stdout);}}
 printf("groups %d D %d-%d tested %lld\n",m,Dlo,Dmax,n);}
