// count compositions of length m<=L with U_c(-1)=0, exactly via 8 primes (CRT bound argument)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
#define NP 8
static u64 P[NP]; static int L;
static u64 V[NP][64]; static long long cnt[64];
static u64 mulm(u64 a,u64 b,u64 p){return (u64)((u128)a*b%p);}
static u64 powm(u64 a,u64 e,u64 p){u64 r=1;while(e){if(e&1)r=mulm(r,a,p);a=mulm(a,a,p);e>>=1;}return r;}
static int isprime(u64 n){ if(n<2)return 0; u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  u64 as[]={2,3,5,7,11,13,17,19,23,29,31,37}; for(int i=0;i<12;i++){u64 a=as[i]%n; if(!a)continue; u64 x=powm(a,d,n); if(x==1||x==n-1)continue; int ok=0; for(int r=1;r<s;r++){x=mulm(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;} return 1;}
static u64 S[64][NP];
static void dfs(int q,int depth){
  // S[depth] holds partial sum for compositions of total length q
  if(q>0){int z=1; for(int j=0;j<NP;j++) if(S[depth][j]){z=0;break;} if(z) cnt[q]++;}
  for(int r=1;q+r<=L;r++){
    for(int j=0;j<NP;j++){ u64 v=V[j][r]; if(q&1) v=(P[j]-v)%P[j]; u64 s=S[depth][j]+v; if(s>=P[j]) s-=P[j]; S[depth+1][j]=s; }
    dfs(q+r,depth+1);
  }
}
int main(int argc,char**argv){
  L=atoi(argv[1]);
  u64 c=(1ULL<<61)-1; int k=0; while(k<NP){ if(isprime(c)) P[k++]=c; c-=2; }
  for(int j=0;j<NP;j++){ u64 p=P[j]; u64 prev=0;
    for(int r=1;r<=L;r++){ // gamma(r)=2^{r-1}/((-1)^r-2^r)
      u64 den = ((r&1)? (p-1):1); u64 t2=powm(2,r,p); den=(den+p-t2)%p;
      u64 g=mulm(powm(2,r-1,p),powm(den,p-2,p),p);
      u64 v = (r==1)? g : ( ( (p-prev)%p + g)%p ); // V_r = t*V_{r-1}+g with t=-1
      V[j][r]=v; prev=v; } }
  for(int j=0;j<NP;j++) S[0][j]=0;
  dfs(0,0);
  long long acc=0; for(int m=1;m<=L;m++){acc+=cnt[m]; printf("%d %lld %lld\n",m,cnt[m],acc);}
  return 0;
}
