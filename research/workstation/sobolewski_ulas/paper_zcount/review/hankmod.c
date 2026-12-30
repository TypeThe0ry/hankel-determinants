// H(n,zeta) = det[S(i+j,zeta)]_{0<=i,j<n} modulo primes p = 1 mod d (zeta -> element of exact order d),
// for 2<=n<=N. Prints n and residues mod 2 primes. Usage: hankmod N d
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static u64 mulm(u64 a,u64 b,u64 p){return (u64)((u128)a*b%p);}
static u64 powm(u64 a,u64 e,u64 p){u64 r=1;a%=p;while(e){if(e&1)r=mulm(r,a,p);a=mulm(a,a,p);e>>=1;}return r;}
static int isprime(u64 n){ for(u64 q=2;q<50;q++){ if(n%q==0) return n==q;} u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  u64 as[]={2,3,5,7,11,13,17,19,23,29,31,37,41}; for(int i=0;i<13;i++){u64 x=powm(as[i],d,n); if(x==1||x==n-1)continue; int ok=0; for(int r=1;r<s;r++){x=mulm(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;} return 1;}
static u64 A[700][700];
int main(int argc,char**argv){
  int N=atoi(argv[1]), d=atoi(argv[2]);
  u64 P[2],Zt[2]; int k=0;
  u64 c=(1ULL<<62)+1; c-= c%d; c+=1+1000*d; // a different range from the supplement
  while(k<2){ if(isprime(c)){ u64 p=c; for(u64 g=2;;g++){ u64 z=powm(g,(p-1)/d,p); int ok=1; for(int q=1;q<d;q++) if(powm(z,q,p)==1) ok=0; if(ok){Zt[k]=z;break;} } P[k++]=p; } c+=d; }
  static u64 S[2][1500];
  for(int j=0;j<2;j++) for(int v=0;v<2*N;v++){ u64 s=0,tp=1; int x=v; while(x){ if(x&1) s=(s+tp)%P[j]; tp=mulm(tp,Zt[j],P[j]); x>>=1;} S[j][v]=s; }
  for(int n=2;n<=N;n++){
    printf("%d",n);
    for(int j=0;j<2;j++){ u64 p=P[j];
      for(int a=0;a<n;a++) for(int b=0;b<n;b++) A[a][b]=S[j][a+b];
      u64 det=1;
      for(int col=0;col<n;col++){ int piv=-1; for(int r=col;r<n;r++) if(A[r][col]){piv=r;break;}
        if(piv<0){det=0;break;}
        if(piv!=col){ for(int b=0;b<n;b++){u64 t=A[col][b];A[col][b]=A[piv][b];A[piv][b]=t;} det=(p-det)%p; }
        det=mulm(det,A[col][col],p); u64 inv=powm(A[col][col],p-2,p);
        for(int r=col+1;r<n;r++) if(A[r][col]){ u64 f=mulm(A[r][col],inv,p);
          for(int b=col;b<n;b++){ A[r][b]=(A[r][b]+p-mulm(f,A[col][b],p))%p; } }
      }
      printf(" %llu",(unsigned long long)det);
    }
    printf("\n");
  }
  return 0;
}
