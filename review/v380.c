// Independent check of #380 on [a,b]: anchor scanning (no stack). Anchors: m with P(m)^2|m, or m<y with P(m)=P(y)=p and P<p between.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64; typedef uint32_t u32;
int main(int argc,char**argv){
  u64 a=strtoull(argv[1],0,10), b=strtoull(argv[2],0,10); // counts n in [a,b]
  u64 M=200000, CH=20000000;
  u32 L=(u32)sqrt((double)(b+2*M))+10; char*c=calloc(L+1,1); u32*pr=malloc(4*(L/4+1000)); int np=0;
  for(u32 i=2;i<=L;i++) if(!c[i]){pr[np++]=i; for(u64 j=(u64)i*i;j<=L;j+=i)c[j]=1;}
  u64 B=0,Bp=0;
  #pragma omp parallel reduction(+:B,Bp)
  { u64*P=malloc(8*(CH+2*M+1)),*r=malloc(8*(CH+2*M+1)); unsigned char*sq=malloc(CH+2*M+1),*cov=malloc(CH+2*M+1);
    #pragma omp for schedule(dynamic,1)
    for(u64 s=a;s<=b;s+=CH){
      u64 e=s+CH-1<b?s+CH-1:b; u64 lo=s>M+2?s-M:2, hi=e+M, len=hi-lo+1;
      for(u64 i=0;i<len;i++){r[i]=lo+i;P[i]=1;sq[i]=0;cov[i]=0;}
      for(int k=0;k<np;k++){u64 p=pr[k]; if(p*p>hi)break; for(u64 m=(lo+p-1)/p*p;m<=hi;m+=p){u64 i=m-lo; int x=0; while(r[i]%p==0){r[i]/=p;x++;} P[i]=p; sq[i]=x>=2;}}
      for(u64 i=0;i<len;i++) if(r[i]>1&&r[i]>P[i]){P[i]=r[i];sq[i]=0;}
      for(u64 i=0;i<len;i++){
        u64 p=P[i]; u64 y=i+1; while(y<len&&P[y]<p)y++;
        int pair = y<len && P[y]==p;
        if(sq[i]||pair){
          u64 l=i; while(l>0&&P[l-1]<=p)l--;
          u64 h=pair?y:i; while(h+1<len&&P[h+1]<=p)h++;
          u64 from=l,to=h; // mark, skipping what is already marked
          for(u64 t=from;t<=to;t++) cov[t]=1;
        }
      }
      for(u64 i=(s>lo?s:lo)-lo;i<=e-lo;i++){B+=cov[i]; Bp+=sq[i];}
    }
  }
  printf("[%llu,%llu] B=%llu Bprime=%llu\n",(unsigned long long)a,(unsigned long long)b,(unsigned long long)B,(unsigned long long)Bp);
}
