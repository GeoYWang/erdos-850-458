/* brute validation: all y<=N with rad(y)rad(y+1)rad(y+2) < 2*F*y */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){ uint64_t N=atoll(argv[1]),F=atoll(argv[2]); uint64_t*r=malloc(8*(N+3)); for(uint64_t i=0;i<=N+2;i++)r[i]=1;
 char*c=calloc(N+3,1); for(uint64_t p=2;p<=N+2;p++) if(!c[p]){ for(uint64_t j=p;j<=N+2;j+=p){c[j]=1; r[j]*=p;} }
 for(uint64_t y=2;y<=N;y++){ unsigned __int128 pr=(unsigned __int128)r[y]*r[y+1]*r[y+2]; if(pr<(unsigned __int128)2*F*y) printf("y=%llu\n",(unsigned long long)y);} }
