/* Erdos 850 (Erdos-Woods): find x<y with rad(x+i)=rad(y+i) for i=0..L-1 (L=3 is the problem; L=2 for sanity).
   Complete search over x<=X, y<=Y: for each x pick the index j whose radical r_j is largest, enumerate all
   z<=Y+j with rad(z)=r_j (z = r_j * s, s smooth over primes of x+j), set y=z-j, and test the other indices. */
#include <stdio.h>
#include <string.h>
#include "common.h"
static uint32_t *spf; static int L; static uint64_t Y, X;
static uint64_t P[3][16]; static int np[3]; static uint64_t rr[3]; static uint64_t cx; static long long found=0, enumerated=0;
static int onlyP(uint64_t v,int i){ for(int t=0;t<np[i];t++){uint64_t p=P[i][t]; if(v%p)return 0; while(v%p==0)v/=p;} return v==1; }
static void test(uint64_t z,int j){ enumerated++; if(z<(uint64_t)j)return; uint64_t y=z-j; if(y<=cx)return;
  for(int i=0;i<L;i++){ if(i==j)continue; if((y+i)%rr[i])return; }
  for(int i=0;i<L;i++){ if(i==j)continue; if(!onlyP(y+i,i))return; }
  found++; printf("FOUND x=%llu y=%llu\n",(unsigned long long)cx,(unsigned long long)y); fflush(stdout); }
static void dfs(int j,int t,u128 z){ if(t==np[j]){ test((uint64_t)z,j); return; }
  u128 lim=(u128)Y+j; while(z<=lim){ dfs(j,t+1,z); z*=P[j][t]; } }
int main(int argc,char**argv){
  L=atoi(argv[1]); X=(uint64_t)strtold(argv[2],0); Y=(uint64_t)strtold(argv[3],0);
  uint64_t N=X+L+1; spf=calloc(N+1,4);
  for(uint64_t i=2;i<=N;i++) if(!spf[i]) for(uint64_t j=i;j<=N;j+=i) if(!spf[j]) spf[j]=i;
  uint64_t X0=argc>4?(uint64_t)strtold(argv[4],0):1; for(cx=X0;cx<=X;cx++){
    int jb=0;
    for(int i=0;i<L;i++){ uint64_t v=cx+i; np[i]=0; rr[i]=1; while(v>1){uint64_t p=spf[v]; P[i][np[i]++]=p; rr[i]*=p; while(v%p==0)v/=p;} if(rr[i]>rr[jb])jb=i; }
    dfs(jb,0,(u128)rr[jb]);
  }
  printf("L=%d x in [%llu,%llu] y<=%llu: found=%lld, z enumerated=%lld\n",L,(unsigned long long)X0,(unsigned long long)X,(unsigned long long)Y,found,enumerated); if(0)printf("L=%d x<=%llu y<=%llu: found=%lld, z enumerated=%lld\n",L,(unsigned long long)X,(unsigned long long)Y,found,enumerated);
}
