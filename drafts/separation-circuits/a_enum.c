/* Own enumeration. Units numbered in breadth-first order from the feed; destinations 0..N-1, N = concentrate, N+1 = tailings.
   For each layout: counts a[k], b[k] of acyclic one-outlet choices (k concentrate outlets) sending the feed to C / T, packed exactly (21 bits each) + recycle bit.
   Distinct keys are written to a binary file. Full fan-out, no pruning. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static int N,d[12]; static const int off[7]={0,1,4,8,13,17,20}; /* field widths 1,3,4,5,4,3,1 hold C(6,k) */
#define H (1u<<22)
static uint64_t T[H]; static long nd=0; static long long tot=0;
static void leaf(void){ tot++;
 uint32_t cm=0; uint64_t A=0,B=0; uint32_t base=(uint32_t)N<<(4*N)|(uint32_t)(N+1)<<(4*(N+1)); uint32_t C[6],D[6];
 for(int i=0;i<N;i++){C[i]=(uint32_t)d[2*i]<<(4*i);D[i]=(uint32_t)d[2*i+1]<<(4*i);}
 for(int m=0;m<(1<<N);m++){ uint32_t f=base,g,h; int k=0;
  for(int i=0;i<N;i++) if(m>>i&1){f|=C[i];k++;} else f|=D[i];
  g=f; for(int r=0;r<3;r++){h=0;for(int i=0;i<N+2;i++)h|=((g>>(4*(g>>(4*i)&15)))&15)<<(4*i);g=h;}
  int ok=1;for(int i=0;i<N;i++)if((int)(g>>(4*i)&15)<N){ok=0;break;}
  if(ok){ if((int)(g&15)==N)A+=1ull<<off[k]; else B+=1ull<<off[k]; } }
 if(!A&&!B)return;
 /* recycle: peel units all of whose outlets are already peeled */
 int peel=0; for(int r=0;r<N;r++)for(int i=0;i<N;i++){int x=d[2*i],y=d[2*i+1]; if((x>=N||peel>>x&1)&&(y>=N||peel>>y&1))peel|=1<<i;}
 cm=peel!=(1<<N)-1;
 uint64_t key=(A|B<<21|(uint64_t)cm<<42)+1; uint32_t s=(uint32_t)((key*0x9E3779B97F4A7C15ull)>>42);
 for(;;s=(s+1)&(H-1)){ if(!T[s]){T[s]=key;nd++;return;} if(T[s]==key)return; } }
static void rec(int pos,int seen){ if(pos==2*N){if(seen==N)leaf();return;} if(pos/2>=seen)return;
 for(int x=0;x<N+2;x++){ if(x<N&&x>seen)continue; d[pos]=x; rec(pos+1,x==seen&&x<N?seen+1:seen);} }
int main(int c,char**v){N=atoi(v[1]);rec(0,1);FILE*f=fopen(v[2],"wb");for(uint32_t s=0;s<H;s++)if(T[s]){uint64_t k=T[s]-1;fwrite(&k,8,1,f);}fclose(f);printf("%lld %ld\n",tot,nd);}
