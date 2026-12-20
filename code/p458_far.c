/* Erdos 458 beyond 1e18.  A counterexample at p_k = P needs >= 2 prime powers (exponent >= 2) inside the prime gap
   (P, P').  Two perfect m-th powers > P differ by > m P^((m-1)/m) >= 2 sqrt(P) > 2e9 for P > 1e18, so if the gap is
   shorter than D they must have different exponents a < b (b >= 3).  We list every pair (r^a, q^b), r,q prime,
   2 <= a < b, q^b in (1e18, X], |r^a - q^b| <= D.  If none lies in a common prime gap, then every counterexample with
   1e18 < P and P' <= X needs a prime gap longer than D. Output pairs are checked by p458_far_check.py. */
#include <stdio.h>
#include <string.h>
#include "common.h"
static u128 iroot(u128 n,int a){ /* floor(n^(1/a)) */
  long double x=powl((long double)n,1.0L/a); u128 r=(u128)x; if(r>0) r--; 
  for(;;){ u128 t=1; int over=0; u128 rr=r+1; for(int i=0;i<a;i++){ if(t> ((u128)-1)/rr){over=1;break;} t*=rr; } if(over||t>n)break; r++; }
  return r; }
static u128 ipow(u128 b,int e){u128 r=1;while(e--)r*=b;return r;}
static void pr128(u128 v){char s[50];int i=49;s[i]=0;do{s[--i]='0'+(int)(v%10);v/=10;}while(v);printf("%s",s+i);}
int main(int argc,char**argv){
  long double Xl=strtold(argv[1],0); u128 X=(u128)Xl; u128 LO=(u128)100000000000000000ULL; /* 1e17: overlaps the exhaustive range */ uint64_t D=strtoull(argv[2],0,10);
  uint64_t QM=(uint64_t)iroot(X,3)+1; /* q^3 <= X */
  uint64_t base=isqrt64(QM)+1; make_primes((uint32_t)base);
  const uint64_t SEG=1<<24; unsigned char*seg=malloc(SEG); long long npairs=0, nq=0;
  for(uint64_t lo=2;lo<=QM;lo+=SEG){ uint64_t hi=lo+SEG; if(hi>QM+1)hi=QM+1; memset(seg,0,hi-lo);
    for(int i=0;i<NPR;i++){uint64_t p=PR[i]; if(p*p>=hi)break; uint64_t st=(lo+p-1)/p*p; if(st<p*p)st=p*p; for(uint64_t j=st;j<hi;j+=p)seg[j-lo]=1;}
    for(uint64_t q=lo;q<hi;q++){ if(seg[q-lo])continue; nq++;
      u128 w=(u128)q*q*q; int b=3;
      while(w<=X){
        if(w>LO){
          for(int a=2;a<b;a++){ u128 r=iroot(w,a);
            for(int d=0;d<2;d++){ u128 rr=r+d; u128 v=ipow(rr,a); u128 diff=v>w?v-w:w-v;
              if(diff<=D && rr<((u128)1<<63) && isprime64((uint64_t)rr)){ npairs++; printf("PAIR ");pr128(rr);printf("^%d ",a);pr128((u128)q);printf("^%d\n",b);} } }
        }
        if(w> X/q) break; w*=q; b++; }
    } }
  printf("DONE X=%.3Le D=%llu primes q<=%llu: %lld, close pairs=%lld\n",Xl,(unsigned long long)D,(unsigned long long)QM,nq,npairs);
}
