// independent recount at primitive d-th root of unity: 22 degree-one primes p=1 mod d just below 2^62
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
#define NP 22
static u64 P[NP], Zr[NP], W[64][8][NP]; static long long cnt[64]; static int L,d;
static u64 mulm(u64 a,u64 b,u64 p){return (u64)((u128)a*b%p);}
static u64 powm(u64 a,u64 e,u64 p){u64 r=1;a%=p;while(e){if(e&1)r=mulm(r,a,p);a=mulm(a,a,p);e>>=1;}return r;}
static int isprime(u64 n){ for(u64 q=2;q<50;q++){ if(n%q==0) return n==q;} u64 dd=n-1;int s=0;while(!(dd&1)){dd>>=1;s++;}
  u64 as[]={2,3,5,7,11,13,17,19,23,29,31,37,41}; for(int i=0;i<13;i++){u64 x=powm(as[i],dd,n); if(x==1||x==n-1)continue; int ok=0; for(int r=1;r<s;r++){x=mulm(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;} return 1;}
static void rec(int q,const u64*s){ u64 t[NP];
  for(int r=1;q+r<=L;r++){ const u64*w=W[r][q%d]; int z=1;
    for(int j=0;j<NP;j++){u64 x=s[j]+w[j]; if(x>=P[j]) x-=P[j]; t[j]=x; z&=(x==0);}
    if(z) cnt[q+r]++; if(q+r<L) rec(q+r,t);} }
int main(int argc,char**argv){ L=atoi(argv[1]); d=atoi(argv[2]);
  u64 c=(1ULL<<62); c-=c%d; c+=1; int k=0;
  while(k<NP){ if(isprime(c)){ u64 p=c; for(u64 g=2;;g++){u64 z=powm(g,(p-1)/d,p); int ok=1; for(int q=1;q<d;q++) if(powm(z,q,p)==1) ok=0; if(ok){Zr[k]=z;break;}} P[k++]=p;} c-=d; }
  for(int j=0;j<NP;j++){ u64 p=P[j],z=Zr[j];
    for(int r=1;r<=L;r++){ u64 v=0;
      for(int lam=1;lam<=r;lam++){ u64 den=(powm(z,lam,p)+p-powm(2,lam,p))%p; if(!den){fprintf(stderr,"bad\n");return 1;}
        v=(v+mulm(powm(z,r-lam,p),mulm(powm(2,lam-1,p),powm(den,p-2,p),p),p))%p; }
      for(int e=0;e<d;e++) W[r][e][j]=mulm(powm(z,e,p),v,p); } }
  u64 s0[NP]={0}; rec(0,s0);
  long long acc=0; for(int m=1;m<=L;m++){acc+=cnt[m]; printf("%d %lld %lld\n",m,cnt[m],acc);} return 0; }
