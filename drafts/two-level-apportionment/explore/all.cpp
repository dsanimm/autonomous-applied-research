#include "lib24.h"
int D; ll cnt=0; time_t t0; vector<vector<vector<int> > > P; 
void parts(int n,int mx,vector<int>&c,vector<vector<int> >&o){ if(!n){o.push_back(c);return;} for(int k=min(n,mx);k>0;k--){c.push_back(k);parts(n-k,k,c,o);c.pop_back();} }
void rec(int rem,int s0,int i0,Tree&G){ if(!rem){cnt++; int r=dead(G,D); if(r){printf("FAIL D=%d at %d ",D,r);pr(G);printf("\n");fflush(stdout);exit(1);} return;}
 for(int s=min(rem,s0);s>0;s--)for(int i=(s==s0?i0:0);i<(int)P[s].size();i++){G.push_back(P[s][i]);rec(rem-s,s,i,G);G.pop_back();}}
int main(int c,char**v){ t0=time(0); int M=atoi(v[1]); P.resize(M+1); for(int s=1;s<=M;s++){vector<int> k;parts(s,s,k,P[s]);} for(D=2;D<=M;D++){Tree G;rec(D,D,0,G);printf("D=%d trees so far %lld, all possible, %lds\n",D,cnt,(long)(time(0)-t0));fflush(stdout);} }
