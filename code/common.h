#include <stdint.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned __int128 u128;
static inline uint64_t mulmod(uint64_t a,uint64_t b,uint64_t m){return (u128)a*b%m;}
static uint64_t powmod(uint64_t a,uint64_t e,uint64_t m){uint64_t r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
/* deterministic Miller-Rabin for all 64-bit n */
static int isprime64(uint64_t n){
  if(n<2)return 0; static const uint64_t sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){if(n%sp[i]==0)return n==sp[i];}
  uint64_t d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){uint64_t x=powmod(sp[i],d,n);if(x==1||x==n-1)continue;int ok=0;
    for(int r=1;r<s;r++){x=mulmod(x,x,n);if(x==n-1){ok=1;break;}} if(!ok)return 0;}
  return 1;}
static uint64_t isqrt64(uint64_t n){uint64_t r=(uint64_t)sqrtl((long double)n);while(r*r>n)r--;while((r+1)*(r+1)<=n)r++;return r;}
static uint32_t *PR; static int NPR;
static void make_primes(uint32_t lim){char*s=calloc(lim+1,1);PR=malloc(sizeof(uint32_t)*(lim/2+10));NPR=0;
  for(uint32_t i=2;i<=lim;i++){if(!s[i]){PR[NPR++]=i;for(uint64_t j=(uint64_t)i*i;j<=lim;j+=i)s[j]=1;}}free(s);}
/* number of divisors of m (m < 2^63); needs PR up to >= cbrt(m) */
static uint64_t tau64(uint64_t m){
  uint64_t t=1;
  for(int i=0;i<NPR;i++){uint64_t p=PR[i]; if(p*p*p>m)break; if(m%p==0){int e=0;while(m%p==0){m/=p;e++;}t*=e+1;}}
  if(m==1)return t;
  if(isprime64(m))return 2*t;
  uint64_t s=isqrt64(m); if(s*s==m)return 3*t;  /* s prime since all primes <= cbrt removed */
  return 4*t; /* product of two distinct primes > cbrt */
}
