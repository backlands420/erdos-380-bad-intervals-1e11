// Erdos #380: B(x)=#{n<=x in a bad interval}, B'(x)=#{n<=x : P(n)^2|n}
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef uint32_t u32;
#define MARG 200000ULL
#define SEG (1u<<17)
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10);
  u32 L=(u32)sqrt((double)(X+2*MARG))+10; char*comp=calloc(L+1,1); u32*pr=malloc(sizeof(u32)*(L/5+100)); int np=0;
  for(u32 i=2;i<=L;i++) if(!comp[i]){pr[np++]=i; for(u64 j=(u64)i*i;j<=L;j+=i) comp[j]=1;}
  // block boundaries: every power of ten is a boundary
  u64 *bd=malloc(sizeof(u64)*200000); int nb=0; bd[nb++]=1;
  for(u64 d=10,prev=0;prev<X;prev=d,d*=10){ u64 hi=d<X?d:X, lo=prev+1; u64 step=50000000ULL; for(u64 a=lo;a<=hi;a+=step){u64 b=a+step-1<hi?a+step-1:hi; if(b+1>bd[nb-1]) bd[nb++]=b+1;} }
  u64*cB=calloc(nb,8),*cP=calloc(nb,8);
  #pragma omp parallel
  {
  u64*rem=malloc(8*SEG); u64*P=malloc(8*SEG); unsigned char*E=malloc(SEG);
  u64 cap=50000000ULL+2*MARG+SEG; unsigned char*cov=malloc(cap);
  struct S{u64 p,start;u32 e;} *st=malloc(sizeof(*st)*200000);
  #pragma omp for schedule(dynamic,1)
  for(int k=0;k<nb-1;k++){
    u64 a=bd[k],b=bd[k+1]; u64 lo=a>MARG+2?a-MARG:2, hi=b+MARG; memset(cov,0,hi-lo);
    int sp=0;
    for(u64 s=lo;s<hi;s+=SEG){
      u32 len=hi-s<SEG?hi-s:SEG;
      for(u32 i=0;i<len;i++){rem[i]=s+i;P[i]=1;E[i]=0;}
      for(int j=0;j<np;j++){u64 p=pr[j]; if(p*p>s+len) break;
        for(u64 m=(s+p-1)/p*p;m<s+len;m+=p){u32 i=m-s; int e=0; u64 r=rem[i]; do{r/=p;e++;}while(r%p==0); rem[i]=r;P[i]=p;E[i]=e;}}
      for(u32 i=0;i<len;i++){
        u64 m=s+i,p=P[i]; u32 e=E[i]; if(rem[i]>1){ if(rem[i]>p){p=rem[i];e=1;} }
        if(m>=a&&m<b&&e>=2) cP[k]++;
        u64 start=m;
        while(sp && st[sp-1].p<p){ sp--; if(st[sp].e>=2) memset(cov+(st[sp].start-lo),1,m-st[sp].start); start=st[sp].start; }
        if(sp && st[sp-1].p==p){ sp--; e+=st[sp].e; start=st[sp].start; }
        st[sp].p=p; st[sp].start=start; st[sp].e=e; sp++;
        if(sp>=200000){fprintf(stderr,"stack\n");exit(1);}
      }
    }
    // pending bad nodes must not reach the counted range
    while(sp){ sp--; if(st[sp].e>=2){ if(st[sp].start<b){fprintf(stderr,"margin too small %llu\n",(unsigned long long)a);exit(1);} } }
    u64 c=0; for(u64 n=a;n<b;n++) if(n>=lo) c+=cov[n-lo]; cB[k]=c;
  }
  }
  u64 B=0,Bp=0,d=10;
  for(int k=0;k<nb-1;k++){B+=cB[k];Bp+=cP[k]; if(bd[k+1]-1==d||k==nb-2){printf("x=%llu B=%llu Bprime=%llu diff=%llu ratio=%.8f\n",(unsigned long long)(bd[k+1]-1),(unsigned long long)B,(unsigned long long)Bp,(unsigned long long)(B-Bp),(double)B/Bp); if(bd[k+1]-1==d) d*=10;}}
}
