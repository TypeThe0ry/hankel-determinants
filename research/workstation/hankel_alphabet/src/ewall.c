/* dbl seqsfile outfile : doubling search e=Phi_kappa(f), f = coding of letter sequence, values in {+-1,+-2,+-3},
   first letter positive, f_j != f_{j+1}, kappa in {1,2,3}. Filter1: integer wall of e nonzero mod q=2^61-1
   for n<=60, i<=600; Filter2: n<=1000, i<=10000. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static const u64 Q=(1ULL<<61)-1;
static inline u64 mulq(u64 a,u64 b){ u128 x=(u128)a*b; u64 lo=(u64)(x&Q), hi=(u64)(x>>61); u64 r=lo+hi; if(r>=Q) r-=Q; return r; }
static inline u64 subq(u64 a,u64 b){ return a>=b?a-b:a+Q-b; }
static u64 powq(u64 a,u64 e){ u64 r=1; while(e){ if(e&1) r=mulq(r,a); a=mulq(a,a); e>>=1;} return r; }
static inline u64 toq(long x){ return x>=0?(u64)x:Q-(u64)(-x); }
/* returns 1 if wall of e[0..L) nonzero for n<=N and i<=I (needs L>=I+2N) */
static int wall(const long*e,int N,int I,u64*r0,u64*r1,u64*r2,u64*pre){
  int L=I+2*N+2;
  for(int i=0;i<L;i++){ r0[i]=1; r1[i]=toq(e[i]); if(!r1[i]) return 0; }
  for(int n=1;n<N;n++){
    int nl=L-2*(n+1)+2; if(nl<=0) break;
    /* batch invert r0[i+2], i<nl */
    pre[0]=r0[2]; for(int i=1;i<nl;i++) pre[i]=mulq(pre[i-1],r0[i+2]);
    u64 inv=powq(pre[nl-1],Q-2);
    for(int i=nl-1;i>=0;i--){
      u64 di = i? mulq(inv,pre[i-1]) : inv; inv=mulq(inv,r0[i+2]);
      u64 num=subq(mulq(r1[i],r1[i+2]),mulq(r1[i+1],r1[i+1]));
      u64 x=mulq(num,di); if(!x && i<=I) return 0; r2[i]=x; }
    u64*t=r0; r0=r1; r1=r2; r2=t;
  }
  return 1;
}
int main(int argc,char**argv){ int N=atoi(argv[1]),I=atoi(argv[2]); long *e=malloc(8*40000); int L=0; while(L<40000&&scanf("%ld",&e[L])==1) L++;
  if(L<I+2*N+2){fprintf(stderr,"too short %d\n",L);return 1;}
  u64*r0=malloc(8*L),*r1=malloc(8*L),*r2=malloc(8*L),*pre=malloc(8*L);
  printf("%s n<=%d i<=%d\n",wall(e,N,I,r0,r1,r2,pre)?"NONZERO":"ZERO",N,I); return 0; }
