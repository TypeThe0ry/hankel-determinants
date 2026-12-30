/* stage4 v0..v15 [Nmax Imax]: integer number wall mod q=2^61-1 via Desnanot-Jacobi, abort at first zero */
#include "common.h"
typedef unsigned __int128 u128; typedef uint64_t u64;
static const u64 Q=(1ULL<<61)-1;
static inline u64 mulq(u64 a,u64 b){ u128 x=(u128)a*b; u64 lo=(u64)(x&Q), hi=(u64)(x>>61); u64 r=lo+hi; if(r>=Q) r-=Q; return r; }
static inline u64 subq(u64 a,u64 b){ return a>=b?a-b:a+Q-b; }
static u64 powq(u64 a,u64 e){ u64 r=1; while(e){ if(e&1) r=mulq(r,a); a=mulq(a,a); e>>=1;} return r; }
int main(int argc,char**argv){
  init_slots(); long v[16]; for(int s=0;s<16;s++) v[s]=atol(argv[1+s]);
  int N=argc>17?atoi(argv[17]):2000, I=argc>18?atoi(argv[18]):30000;
  int L=I+2*N+2; if(L>JMAX){fprintf(stderr,"JMAX\n");return 1;}
  u64 *r0=malloc(8*(L+2)),*r1=malloc(8*(L+2)),*r2=malloc(8*(L+2));
  for(int i=0;i<L;i++){ long x=v[SLOT[i]]; r0[i]=1; r1[i]=(u64)((x%(long)Q+(long)Q)%(long)Q); if(!r1[i]){printf("ZERO a_%d\n",i);return 0;} }
  /* r0 = row n-1, r1 = row n ; next row n+1: H_i(n+1)=(H_i(n)H_{i+2}(n)-H_{i+1}(n)^2)/H_{i+2}(n-1) */
  int len=L; /* row n valid for i < len_n where len_n = L-2n+2 */
  for(int n=1;n<N;n++){
    int newlen=L-2*(n+1)+2;
    for(int i=0;i<newlen;i++){
      u64 num=subq(mulq(r1[i],r1[i+2]),mulq(r1[i+1],r1[i+1]));
      u64 d=r0[i+2]; if(!d){ printf("ZERO divisor at i=%d n=%d\n",i+2,n-1); return 0; }
      u64 x=mulq(num,powq(d,Q-2));
      if(!x && i<=I){ printf("ZERO H_%d(%d) mod q\n",i,n+1); return 0; }
      r2[i]=x; }
    u64*t=r0; r0=r1; r1=r2; r2=t; len=newlen;
  }
  printf("OK integer wall nonzero mod 2^61-1 for n<=%d, i<=%d\n",N,I);
  return 0;
}
