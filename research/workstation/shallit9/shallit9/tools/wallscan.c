// Mod-p Hankel wall scan via Desnanot-Jacobi: H_{n+1}(k)=(H_n(k)H_n(k+2)-H_n(k+1)^2)/H_{n-1}(k+2)
// usage: wallscan p N K   -> checks 1<=n<=N, 0<=k<=K. Stops at first zero (reports it).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 P;
static inline u64 mul(u64 a,u64 b){return (u128)a*b%P;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;}
int term(u64 i){int s=1;int nb=0;u64 t=i;while(t){nb++;t>>=1;}
 static const int M[5][2]={{0,0},{1,2},{2,3},{1,4},{3,2}};
 for(int b=nb-1;b>=0;b--)s=M[s][(i>>b)&1];return s;}
int main(int c,char**v){P=strtoull(v[1],0,10);long N=atol(v[2]),K=atol(v[3]);
 long W=K+2*N+2; u64*A=malloc(8*W),*B=malloc(8*W),*C=malloc(8*W),*D=malloc(8*W),*pre=malloc(8*W);
 // A=H_{n-1}, B=H_n
 for(long k=0;k<W;k++){A[k]=1;B[k]=term(k)%P;}
 long zeros=0;
 for(long k=0;k<=K;k++)if(B[k]==0){printf("ZERO n=1 k=%ld\n",k);zeros++;}
 for(long n=1;n<N;n++){ long w=W-2*n; // H_{n+1} valid for k< W-2n
  // denominators A[k+2]
  u64 acc=1;for(long k=0;k<w;k++){pre[k]=acc;if(A[k+2]==0){printf("DIV0 n=%ld k=%ld (zero at n-1)\n",n,k);return 2;}acc=mul(acc,A[k+2]);}
  u64 inv=pw(acc,P-2);
  for(long k=w-1;k>=0;k--){u64 ik=mul(inv,pre[k]);inv=mul(inv,A[k+2]);
   u64 num=(mul(B[k],B[k+2])+P-mul(B[k+1],B[k+1]))%P; C[k]=mul(num,ik);}
  for(long k=0;k<=K&&k<w;k++)if(C[k]==0){printf("ZERO n=%ld k=%ld\n",n+1,k);zeros++;}
  if(zeros){printf("stopping after first zero layer\n");return 1;}
  u64*t=A;A=B;B=C;C=t; if(!C)C=D;
  if(n%100==0){fprintf(stderr,"n=%ld ok\n",n+1);}
 }
 printf("p=%llu N=%ld K=%ld: no zeros\n",P,N,K);return 0;}
