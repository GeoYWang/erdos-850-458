/* Erdos 850, S-unit search with huge y.
   For each x in [X0,X]: y+j must have exactly the primes of x+j, so z=y+j = rad(x+j)*s with s built from those primes.
   We pick the index j with the largest radical, enumerate every such z with log z <= logB (any size, tracked as a
   double log plus residues), and keep only z with z == j-i (mod rad(x+i)) for every other i, i.e. rad(x+i) | y+i.
   Survivors are printed as exponent vectors and verified exactly (big integers) by p850big_verify.py.
   Completeness: every pair x<y<=B (minus rounding at the very top of the range) with x in [X0,X] is printed. */
#include <stdio.h>
#include <string.h>
#include "common.h"
#include "mini_gmp.h"
static uint32_t *spf; static int L; static double logB;
static uint64_t P[3][16]; static int np[3]; static uint64_t rr[3]; static uint64_t cx; static int jb;
static int ex[16]; static long long leaves=0, surv=0, genuine=0; static mpz_t Z,T;
static void dfs(int t,double lg,uint64_t res[3]){
  if(t==np[jb]){ leaves++;
    for(int i=0;i<L;i++){ if(i==jb)continue; uint64_t want=((int64_t)jb-i+(int64_t)rr[i]*4)%rr[i]; if(res[i]!=want)return; }
    surv++;
    /* exact check with big integers: z = prod p^(e+1), y = z - jb */
    __gmpz_set_ui(Z,1); for(int u=0;u<np[jb];u++) for(int e=0;e<=ex[u];e++) __gmpz_mul_ui(Z,Z,P[jb][u]);
    __gmpz_sub_ui(Z,Z,jb); if(__gmpz_cmp_ui(Z,cx)<=0) return;   /* need y > x */
    for(int i=0;i<L;i++){ if(i==jb)continue; __gmpz_add_ui(T,Z,i);
      for(int u=0;u<np[i];u++){ if(!__gmpz_divisible_ui_p(T,P[i][u])) return; while(__gmpz_divisible_ui_p(T,P[i][u])) __gmpz_divexact_ui(T,T,P[i][u]); }
      if(__gmpz_cmp_ui(T,1)!=0) return; }
    genuine++; printf("PAIR x=%llu y=%s (via index %d:",(unsigned long long)cx,__gmpz_get_str(NULL,10,Z),jb);
    for(int u=0;u<np[jb];u++)printf(" %llu^%d",(unsigned long long)P[jb][u],ex[u]+1); printf(" minus %d)\n",jb); fflush(stdout); return; }
  uint64_t r2[3]; memcpy(r2,res,sizeof(r2)); double lp=log((double)P[jb][t]); ex[t]=0;
  while(lg<=logB){ dfs(t+1,lg,r2); ex[t]++; lg+=lp; for(int i=0;i<L;i++) if(i!=jb) r2[i]=mulmod(r2[i],P[jb][t]%rr[i],rr[i]); }
}
int main(int argc,char**argv){
  L=atoi(argv[1]); uint64_t X0=(uint64_t)strtold(argv[2],0), X=(uint64_t)strtold(argv[3],0); logB=atof(argv[4])*log(10.0);
  __gmpz_init(Z); __gmpz_init(T); uint64_t N=X+L+1; spf=calloc(N+1,4);
  for(uint64_t i=2;i<=N;i++) if(!spf[i]) for(uint64_t j=i;j<=N;j+=i) if(!spf[j]) spf[j]=i;
  for(cx=X0;cx<=X;cx++){
    jb=0;
    for(int i=0;i<L;i++){ uint64_t v=cx+i; np[i]=0; rr[i]=1; while(v>1){uint64_t p=spf[v]; P[i][np[i]++]=p; rr[i]*=p; while(v%p==0)v/=p;} }
    { double best=1e300; for(int i=0;i<L;i++){ double c=1,lr=log((double)rr[i]); for(int u=0;u<np[i];u++) c*=(logB-lr)/log((double)P[i][u])+1; if(c<best){best=c;jb=i;} } }
    uint64_t res[3]; for(int i=0;i<L;i++) res[i]= (i==jb)?0: rr[jb]%rr[i];
    dfs(0,log((double)rr[jb]),res);
  }
  fprintf(stdout,"DONE L=%d x in [%llu,%llu] log10B=%s leaves=%lld congruence-survivors=%lld genuine=%lld\n",L,(unsigned long long)X0,(unsigned long long)X,argv[4],leaves,surv,genuine);
}
