/* Erdos 850, complete search over the LARGER element y <= T (any x < y).
   Lemma: if x<y and rad(x+i)=rad(y+i) for i=0,1,2, then every prime of y(y+1)(y+2) divides y-x, so
   R := rad(y(y+1)(y+2)) <= y-x < y.  With rho_i = rad(y+i): rho_0*rho_1*rho_2 = g*R < 2y (g=2 if y even).
   Hence min rho_i <= (2y)^(1/3): one term t=y+i has rad(t)=r with r^3 < 2y <= 2t.
   We enumerate all t<=T+2 with rad(t)=r, r^3 < 2t (r squarefree, t = r*s, s built from primes of r), and for each
   placement y=t-i test the exact condition rad(y)rad(y+1)rad(y+2) < 2y by factoring the two other terms.
   Every y surviving is printed (it would be an abc triple (y(y+2),1,(y+1)^2) of quality > 2). */
#include <stdio.h>
#include "common.h"
static uint64_t gcd64(uint64_t a,uint64_t b){while(b){uint64_t t=a%b;a=b;b=t;}return a;}
static uint64_t rho_f(uint64_t n){ if(n%2==0)return 2; for(uint64_t c=1;;c++){ uint64_t x=2,y=2,d=1,q=1,ys=2; int m=64;
    uint64_t r=1; do{ x=y; for(uint64_t i=0;i<r;i++) y=(mulmod(y,y,n)+c)%n; uint64_t k=0; do{ ys=y;
        for(int i=0;i<m && k<r;i++,k++){ y=(mulmod(y,y,n)+c)%n; q=mulmod(q,x>y?x-y:y-x,n);} d=gcd64(q,n);}while(k<r && d==1); r*=2;}while(d==1);
    if(d==n){ do{ ys=(mulmod(ys,ys,n)+c)%n; d=gcd64(x>ys?x-ys:ys-x,n);}while(d==1); }
    if(d!=n) return d; } }
/* radical of n (n < 2^63) */
static uint64_t radc(uint64_t n){ uint64_t r=1;
  for(int i=0;i<168;i++){ uint64_t p=PR[i]; if(n%p==0){ r*=p; while(n%p==0)n/=p; } }
  /* stack of cofactors */
  uint64_t st[64]; int sp=0; if(n>1) st[sp++]=n; uint64_t seen[64]; int ns=0;
  while(sp){ uint64_t c=st[--sp]; if(c==1)continue;
    if(isprime64(c)){ int dup=0; for(int j=0;j<ns;j++) if(seen[j]==c){dup=1;break;} if(!dup){seen[ns++]=c; r*=c;} continue; }
    uint64_t s=isqrt64(c); if(s*s==c){ st[sp++]=s; continue; }
    uint64_t d=rho_f(c); st[sp++]=d; st[sp++]=c/d; }
  return r; }
static uint32_t *spf; static double logT; static uint64_t ps[16]; static int k; static uint64_t R0;
static long long ncand=0, nsurv=0, nplace=0; static uint64_t T; static uint64_t F=1; /* F>1 only for validation */
static void check(uint64_t t){
  ncand++;
  for(int i=0;i<3;i++){ if(t<(uint64_t)i+1) continue; uint64_t y=t-i; if(y<2||y>T) continue; nplace++;
    /* rad(t) = R0 known */
    u128 lim2=(u128)2*y*F; uint64_t prod=R0;
    int ok=1;
    for(int j=0;j<3 && ok;j++){ if(j==i)continue; uint64_t rj=radc(y+j); if((u128)prod*rj>=lim2) ok=0; else prod*=rj; }
    if(ok){ nsurv++; printf("SURVIVOR y=%llu rad-product=%llu\n",(unsigned long long)y,(unsigned long long)prod); fflush(stdout);} }
}
static void dfs(int i,u128 t){ if(i==k){ /* need R0^3 < 2t */ if((u128)R0*R0*R0 < (u128)2*t*F) check((uint64_t)t); return; }
  while(t<=(u128)T+2){ dfs(i+1,t); t*=ps[i]; } }
int main(int argc,char**argv){
  T=(uint64_t)strtold(argv[1],0); int part=atoi(argv[2]), nparts=atoi(argv[3]); if(argc>4) F=strtoull(argv[4],0,10);
  make_primes(2000);
  uint64_t Rm=(uint64_t)cbrtl(2.0L*F*(T+2))+2;
  spf=calloc(Rm+1,4); for(uint64_t i=2;i<=Rm;i++) if(!spf[i]) for(uint64_t j=i;j<=Rm;j+=i) if(!spf[j]) spf[j]=i;
  /* mode: if argv[5]=="even", only r == 2 (mod 4), split as r = 2+4j with j == part (mod nparts) */
  int even=(argc>5 && argv[5][0]=='e');
  uint64_t rstart= even? 2+4*(uint64_t)part : 2+part, rstep= even? 4*(uint64_t)nparts : (uint64_t)nparts;
  for(uint64_t r=rstart;r<=Rm;r+=rstep){ uint64_t v=r; k=0; int sqf=1; while(v>1){uint64_t p=spf[v]; v/=p; if(v%p==0){sqf=0;break;} ps[k++]=p;} if(!sqf)continue;
    R0=r; dfs(0,(u128)r); }
  /* r=1: t=1 only */
  printf("DONE T=%llu %s part %d/%d: t-candidates=%lld placements=%lld survivors=%lld\n",(unsigned long long)T,even?"even-r":"r mod nparts",part,nparts,ncand,nplace,nsurv); }
