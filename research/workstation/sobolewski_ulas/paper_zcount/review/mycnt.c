// Independent recount of zeros of U_c(-1) by composition size, residues modulo 7 primes just below 2^62
// (product > 2^433 > 2*L*D for L<=34, see bound_x0.py). gamma, V computed directly (not by recursion).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
#define NP 7
static u64 P[NP], W[64][NP]; static long long cnt[64]; static int L;
static u64 mulm(u64 a,u64 b,u64 p){return (u64)((u128)a*b%p);}
static u64 powm(u64 a,u64 e,u64 p){u64 r=1;a%=p;while(e){if(e&1)r=mulm(r,a,p);a=mulm(a,a,p);e>>=1;}return r;}
static int isprime(u64 n){ for(u64 q=2;q<50;q++){ if(n%q==0) return n==q;} u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  u64 as[]={2,3,5,7,11,13,17,19,23,29,31,37,41}; for(int i=0;i<13;i++){u64 x=powm(as[i],d,n); if(x==1||x==n-1)continue; int ok=0; for(int r=1;r<s;r++){x=mulm(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;} return 1;}
// W[r][j] = V_r(-1) mod P[j];  Wn = -W
static u64 Wn[64][NP];
static void rec(int q, const u64 *s){
  u64 t[NP];
  for(int r=1;q+r<=L;r++){
    const u64 *w = (q&1)? Wn[r] : W[r];
    int z=1;
    for(int j=0;j<NP;j++){ u64 x=s[j]+w[j]; if(x>=P[j]) x-=P[j]; t[j]=x; z&=(x==0); }
    if(z) cnt[q+r]++;
    if(q+r<L) rec(q+r,t);
  }
}
int main(int argc,char**argv){
  L=atoi(argv[1]); int k=0; u64 c=(1ULL<<62)-1;
  while(k<NP){ if(isprime(c)) P[k++]=c; c-=2; }
  for(int j=0;j<NP;j++){ u64 p=P[j];
    for(int r=1;r<=L;r++){ u64 v=0;
      for(int lam=1;lam<=r;lam++){ // (-1)^{r-lam} * 2^{lam-1} / ((-1)^lam - 2^lam)
        u64 den = ((lam&1)? p-1 : 1); den=(den+p-powm(2,lam,p))%p;
        u64 g=mulm(powm(2,lam-1,p),powm(den,p-2,p),p);
        if((r-lam)&1) g=(p-g)%p;
        v=(v+g)%p; }
      W[r][j]=v; Wn[r][j]=(p-v)%p; } }
  u64 s0[NP]={0}; rec(0,s0);
  long long acc=0; for(int m=1;m<=L;m++){acc+=cnt[m]; printf("%d %lld %lld\n",m,cnt[m],acc);}
  return 0;
}
