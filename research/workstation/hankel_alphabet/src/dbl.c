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
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); FILE*fo=fopen(argv[2],"w");
  static char name[4000][64]; static int nl[4000]; static char *seq[4000]; int ns=0; char buf[7000];
  while(fscanf(f,"%63s %d %6999s",name[ns],&nl[ns],buf)==3){ seq[ns]=strdup(buf); ns++; }
  int LF=strlen(seq[0]); fprintf(stderr,"%d sequences, LF=%d\n",ns,LF);
  long t1=0,p1=0,p2=0; int VAL[6]={1,-1,2,-2,3,-3};
  #pragma omp parallel reduction(+:t1,p1,p2)
  { int L2=2*LF; long*e=malloc(8*L2); u64*r0=malloc(8*L2),*r1=malloc(8*L2),*r2=malloc(8*L2),*pre=malloc(8*L2); long*fv=malloc(8*LF);
    #pragma omp for schedule(dynamic,1)
    for(int s=0;s<ns;s++){
      int L=nl[s]; long tot=1; for(int t=0;t<L;t++) tot*=6;
      for(long c=0;c<tot;c++){
        int v[8]; long y=c; for(int t=0;t<L;t++){ v[t]=VAL[y%6]; y/=6; }
        if(v[0]<0) continue;
        int ok=1; for(int j=0;j<LF;j++){ fv[j]=v[seq[s][j]-'0']; if(j&&fv[j]==fv[j-1]){ok=0;break;} } if(!ok) continue;
        for(int kap=1;kap<=3;kap++){
          for(int j=0;j<LF;j++){ long sg=(j&1)?-1:1; e[2*j]=sg*kap; e[2*j+1]=sg*fv[j]; }
          t1++;
          if(!wall(e,20,200,r0,r1,r2,pre)) continue;
          if(!wall(e,60,600,r0,r1,r2,pre)) continue; p1++;
          int okk=wall(e,1000,10000,r0,r1,r2,pre);
          int vals[16],nv=0; long cand[8]={kap,-kap}; int nc=2; for(int t=0;t<L;t++){cand[nc++]=v[t];cand[nc++]=-v[t];}
          for(int a=0;a<nc;a++){ int dup=0; for(int b=0;b<nv;b++) if(vals[b]==cand[a]) dup=1; if(!dup) vals[nv++]=cand[a]; }
          #pragma omp critical
          { fprintf(fo,"%s F1 %s nletters=%d coding=",okk?"F2PASS":"F2FAIL",name[s],L); for(int t=0;t<L;t++) fprintf(fo,"%d%c",v[t],t==L-1?' ':','); fprintf(fo,"kappa=%d nvals=%d\n",kap,nv); fflush(fo); }
          if(okk) p2++;
        }
      }
    }
  }
  printf("RESULT tested=%ld passF1=%ld passF2=%ld\n",t1,p1,p2);
  return 0;
}
