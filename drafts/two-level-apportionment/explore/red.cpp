#include "lib.h"
// reduced model: extras only. groups gr[], rates; state=counts bit relative to floor. returns death time in units of period of slowest*..., with slack mu
int G_[8],nn,mg; double rt[8];
double red(double mu,double Tmax,double dt){ vector<int> S(1,0); vector<double> ph(nn,0); 
 for(double t=dt;t<Tmax;t+=dt){ int inc=0; for(int j=0;j<nn;j++){ph[j]+=rt[j]*dt; if(ph[j]>=1){ph[j]-=1;inc|=1<<j;}}
  bool al[256]={0}; // upward closure
  for(size_t q=0;q<S.size();q++){int s=S[q]; int need=inc&~s, base=s&~inc; // need ones get seat-> bit 0 ; 
     int fr=((1<<nn)-1)&~base; for(int x=fr;;x=(x-1)&fr){al[base|x]=1; if(!x)break;} }
  S.clear(); for(int s=0;s<(1<<nn);s++)if(al[s]){ double d[4]={0}; for(int j=0;j<nn;j++)d[G_[j]]+=((s>>j)&1)-ph[j]; double P=0,N=0; for(int i=0;i<mg;i++){if(d[i]>0)P+=d[i];else N-=d[i];} if(P<=1+mu&&N<=1+mu)S.push_back(s);}
  if(S.empty())return t; } return 0;}
int main(int c,char**v){ srand(atoi(v[2])); double T=atof(v[1]); time_t t0=time(0); mg=3; double best=1e9; int mode=atoi(v[3]); ll n=0;
 while(time(0)-t0<T){ n++;
  if(mode==0){nn=4;int g[4]={0,2,1,0};for(int j=0;j<4;j++)G_[j]=g[j]; rt[0]=1;rt[1]=pow(30,U());rt[2]=rt[1]*pow(10,U()*1.3-.3);rt[3]=rt[2]*pow(10,U()*1.3-.3);}
  if(mode==1){nn=3;for(int j=0;j<3;j++){G_[j]=j;rt[j]=pow(20,U());}}
  if(mode==2){nn=5;int g[5]={0,1,2,0,1};for(int j=0;j<5;j++){G_[j]=g[j];rt[j]=pow(20,U());}}
  if(mode==3){nn=4;for(int j=0;j<4;j++){G_[j]=j?R(3):0;rt[j]=pow(25,U());}}
  if(mode==4){nn=4;int g[4]={0,0,1,1};for(int j=0;j<4;j++){G_[j]=g[j];rt[j]=pow(25,U());}}
  double mx=0;for(int j=0;j<nn;j++)mx=max(mx,rt[j]); double mn=1e9;for(int j=0;j<nn;j++)mn=min(mn,rt[j]);
  double d=red(.01,3./mn,.02/mx); if(d&&d*mx<best){best=d*mx;printf("cost %.2f death %.3f :",best,d*mn);for(int j=0;j<nn;j++)printf(" g%d:%.3f",G_[j],rt[j]/mn);printf("\n");fflush(stdout);} }
 printf("mode %d n %lld\n",mode,n);}
