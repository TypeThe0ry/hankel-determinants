// count compositions of length m<=L with U_c(zeta_d)=0; residues modulo NP primes p = 1 mod d (one prime ideal each)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
#define MAXP 48
static int NP; static u64 P[MAXP], Z[MAXP]; static int L,d;
static u64 V[MAXP][64], ZP[MAXP][64]; static long long cnt[64];
static u64 mulm(u64 a,u64 b,u64 p){return (u64)((u128)a*b%p);}
static u64 powm(u64 a,u64 e,u64 p){u64 r=1;a%=p;while(e){if(e&1)r=mulm(r,a,p);a=mulm(a,a,p);e>>=1;}return r;}
static int isprime(u64 n){ if(n<2)return 0; u64 dd=n-1;int s=0;while(!(dd&1)){dd>>=1;s++;}
  u64 as[]={2,3,5,7,11,13,17,19,23,29,31,37}; for(int i=0;i<12;i++){u64 a=as[i]%n; if(!a)continue; u64 x=powm(a,dd,n); if(x==1||x==n-1)continue; int ok=0; for(int r=1;r<s;r++){x=mulm(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;} return 1;}
static u64 S[64][MAXP];
static void dfs(int q,int depth){
  if(q>0){int z=1; for(int j=0;j<NP;j++) if(S[depth][j]){z=0;break;} if(z) cnt[q]++;}
  for(int r=1;q+r<=L;r++){
    for(int j=0;j<NP;j++){ u64 s=S[depth][j]+mulm(ZP[j][q%d],V[j][r],P[j]); if(s>=P[j]) s-=P[j]; S[depth+1][j]=s; }
    dfs(q+r,depth+1);
  }
}
int main(int argc,char**argv){
  L=atoi(argv[1]); d=atoi(argv[2]); NP=atoi(argv[3]);
  u64 c=((1ULL<<61)-1); c-= (c%d); c+=1; int k=0;  // c = 1 mod d
  while(k<NP){ if(isprime(c)){ // find element of exact order d
      u64 p=c; for(u64 g=2;;g++){ u64 z=powm(g,(p-1)/d,p); int ok=(z!=0); for(int q=1;q<d;q++) if(d%q==0 && powm(z,q,p)==1) ok=0; if(ok){Z[k]=z;break;} }
      P[k++]=c; }
    c-=d; }
  for(int j=0;j<NP;j++){ u64 p=P[j], z=Z[j]; ZP[j][0]=1; for(int i=1;i<d;i++) ZP[j][i]=mulm(ZP[j][i-1],z,p);
    u64 prev=0;
    for(int r=1;r<=L;r++){ u64 den=(powm(z,r,p)+p-powm(2,r,p))%p; if(!den){fprintf(stderr,"bad prime\n");return 1;}
      u64 g=mulm(powm(2,r-1,p),powm(den,p-2,p),p);
      u64 v=(r==1)? g : (mulm(z,prev,p)+g)%p; V[j][r]=v; prev=v; } }
  dfs(0,0);
  long long acc=0; for(int m=1;m<=L;m++){acc+=cnt[m]; printf("%d %lld %lld\n",m,cnt[m],acc);}
  return 0;
}
