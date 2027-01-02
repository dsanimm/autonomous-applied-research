#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cmath>
#include <ctime>
#include <algorithm>
#include <cstring>
using namespace std; typedef long long ll; typedef vector<vector<int> > Tree;
// returns first house size <=H with no reachable quota allocation, 0 if none
inline int dead(const Tree&G,int H){
  int w[24],g[24],n=0,m=G.size(); ll D=0; vector<ll> W(m,0);
  for(int i=0;i<m;i++)for(size_t j=0;j<G[i].size();j++){w[n]=G[i][j];g[n]=i;W[i]+=w[n];D+=w[n];n++;}
  vector<int> gm(m,0); for(int j=0;j<n;j++)gm[g[j]]|=1<<j;
  static unsigned char A[1<<21],B[1<<21]; A[0]=1; vector<int> L(1,0),N;
  ll r[24]={0}; ll gr[24]={0}; if(H>D)H=D;
  for(int t=1;t<=H;t++){
    int inc=0,zero=0; for(int j=0;j<n;j++){r[j]+=w[j]; if(r[j]>=D){r[j]-=D;inc|=1<<j;} if(!r[j])zero|=1<<j;}
    int ginc=0,gz=0; for(int i=0;i<m;i++){gr[i]+=W[i]; if(gr[i]>=D){gr[i]-=D;ginc|=1<<i;} if(!gr[i])gz|=1<<i;}
    // group seats minus group floor = popcount(bits)+ sum member floors - group floor ; track offset
    static ll fl[24],gf[24]; if(t==1){memset(fl,0,sizeof fl);memset(gf,0,sizeof gf);}
    for(int j=0;j<n;j++)if(inc>>j&1)fl[j]++; for(int i=0;i<m;i++)if(ginc>>i&1)gf[i]++;
    int off[24]; for(int i=0;i<m;i++)off[i]=-gf[i]; for(int j=0;j<n;j++)off[g[j]]+=fl[j];
    N.clear();
    for(size_t q=0;q<L.size();q++){int s=L[q]; int need=inc&~s; // members below new floor
      if(need&(need-1))continue; 
      for(int j=0;j<n;j++){ if(need&&!(need>>j&1))continue; 
        // new bit vector: s - inc + e_j
        int up=s&~inc; // those with bit1 and inc -> 0 ; bit1, no inc -> stays 1; bit0 inc -> -1 => needs seat ->0
        int b; if(need) b=up; else { if(up>>j&1)continue; b=up|(1<<j);} 
        if(b&zero)continue; bool ok=true; for(int i=0;i<m&&ok;i++){int v=off[i]+__builtin_popcount(b&gm[i]); if(v<0||v>1||(v==1&&(gz>>i&1)))ok=false;}
        if(ok&&!B[b]){B[b]=1;N.push_back(b);} if(need)break; } }
    for(size_t q=0;q<L.size();q++)A[L[q]]=0; for(size_t q=0;q<N.size();q++)B[N[q]]=0; L=N; if(L.empty())return t; }
  return 0;}
inline int R(int n){return (int)((((unsigned long long)rand()<<30)^((ll)rand()<<15)^rand())%n);} inline double U(){return (rand()+.5)/(RAND_MAX+1.);}
inline void pr(const Tree&G){for(size_t i=0;i<G.size();i++){printf("[");for(size_t j=0;j<G[i].size();j++)printf("%d%s",G[i][j],j+1<G[i].size()?",":"]");}}
