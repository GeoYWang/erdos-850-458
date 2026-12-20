/* Erdos 458: lcm(1..p_{k+1}-1) / lcm(1..p_k) = prod of q over prime powers q^a (a>=2) in (p_k,p_{k+1}).
   A counterexample needs this product >= p_k, hence (see REPORT.md) at least two prime powers in one prime gap.
   Enumerate all prime powers q^a<=X, a>=2, sort, and for each maximal run of consecutive prime powers with no
   prime between them, compute prod q and compare with the prime just below the run. */
#include <stdio.h>
#include <string.h>
#include "common.h"
static int cmp(const void*a,const void*b){uint64_t x=((uint64_t*)a)[0],y=((uint64_t*)b)[0];return x<y?-1:x>y;}
int main(int argc,char**argv){
  long double Xl=strtold(argv[1],0); uint64_t X=(uint64_t)Xl; uint64_t Q=isqrt64(X);
  /* odd-only sieve to Q */
  uint64_t half=Q/2+1; unsigned char*s=calloc(half,1);
  for(uint64_t i=3;i*i<=Q;i+=2) if(!s[i/2]) for(uint64_t j=i*i;j<=Q;j+=2*i) s[j/2]=1;
  make_primes(2000000);
  uint64_t cap=60000000ULL+ (uint64_t)(1.2L*Q/logl(Q)); uint64_t (*pp)[2]=malloc(cap*16); uint64_t np=0;
  for(uint64_t q=2;q<=Q;q=(q==2?3:q+2)){ if(q>2 && s[q/2])continue;
    u128 v=(u128)q*q; while(v<=X){pp[np][0]=(uint64_t)v;pp[np][1]=q;np++; v*=q;} }
  fprintf(stderr,"prime powers: %llu\n",(unsigned long long)np);
  qsort(pp,np,16,cmp);
  uint64_t nclusters=0, worst_i=0; long double worst=0; /* max of prod/prevprime */
  #define MAXREP 200
  uint64_t i=0;
  while(i<np){
    uint64_t j=i; /* extend run while no prime in (pp[j],pp[j+1]) */
    while(j+1<np){ uint64_t a=pp[j][0],b=pp[j+1][0]; int found=0; for(uint64_t t=a+1;t<b;t++) if(isprime64(t)){found=1;break;} if(found)break; j++; }
    if(j>i){ nclusters++;
      uint64_t P=pp[i][0]-1; while(!isprime64(P))P--;
      long double prod=1; for(uint64_t t=i;t<=j;t++) prod*=pp[t][1];
      long double ratio=prod/P;
      if(ratio>worst){worst=ratio;worst_i=i;}
      if(nclusters<=MAXREP || ratio>=0.01L || prod>=P){
        printf("cluster prevprime=%llu members:",(unsigned long long)P);
        for(uint64_t t=i;t<=j;t++)printf(" %llu=%llu^",(unsigned long long)pp[t][0],(unsigned long long)pp[t][1]),
          printf("%d",(int)lroundl(logl((long double)pp[t][0])/logl((long double)pp[t][1])));
        printf("  prod_q/p_k=%.6Lg%s\n",ratio, prod>=P?"  <<< COUNTEREXAMPLE":"");
      }
    }
    i=j+1;
  }
  printf("X=%.3Lg: prime powers=%llu, gaps containing >=2 prime powers=%llu, max prod_q/p_k=%.6Lg (cluster starting %llu)\n",
    Xl,(unsigned long long)np,(unsigned long long)nclusters,worst,(unsigned long long)pp[worst_i][0]);
}
