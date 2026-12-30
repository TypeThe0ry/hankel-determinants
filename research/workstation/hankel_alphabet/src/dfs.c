/* Exhaustive DFS for sequences over F_p^* whose whole number wall (all H_i(n), n>=1) is nonzero.
   Normalisation a0=a1=1 (scalings a_j -> u c^j a_j). usage: dfs p splitdepth maxL */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>
#define MAXL 400
static int P, INV[64], MAXLEN;
typedef struct { uint8_t D[MAXL][MAXL/2+3]; uint8_t a[MAXL]; } St;
/* set a_L = v; compute antidiagonal L; return 1 if all nonzero */
static inline int push(St*s,int L,int v){
  s->a[L]=v; s->D[L][0]=1; s->D[L][1]=v; if(!v) return 0;
  int top=L/2+1;
  for(int np=2;np<=top;np++){ int n=np-1;
    int x=(s->D[L-2][n]*s->D[L][n] - s->D[L-1][n]*s->D[L-1][n])%P; if(x<0)x+=P;
    x = x*INV[s->D[L-2][n-1]]%P;
    if(!x) return 0; s->D[L][np]=x; }
  return 1;
}
static long gmax=0; static uint8_t best[MAXL]; static long totalnodes=0;
static long dfs(St*s,int L,long*maxd){ /* a_0..a_{L-1} set; try a_L */
  long nodes=0;
  if(L>*maxd){ *maxd=L;
    if(L>gmax){
      #pragma omp critical
      { if(L>gmax){ gmax=L; memcpy(best,s->a,L); fprintf(stderr,"new max length %d: ",L); for(int j=0;j<L;j++) fprintf(stderr,"%c","0123456789abcdefghijklmnopqrstuvwxyz"[s->a[j]]); fprintf(stderr,"\n"); fflush(stderr);} }
    }
  }
  if(L>=MAXLEN) return 0;
  for(int v=1;v<P;v++){ if(push(s,L,v)){ nodes++; nodes+=dfs(s,L+1,maxd);} }
  return nodes;
}
/* collect prefixes of length d */
static uint8_t (*pre)[64]; static long npre=0,cappre=0;
static void collect(St*s,int L,int d){
  if(L==d){ if(npre==cappre){cappre=cappre?2*cappre:1024; pre=realloc(pre,cappre*64);} memcpy(pre[npre++],s->a,d); return; }
  for(int v=1;v<P;v++) if(push(s,L,v)) collect(s,L+1,d);
}
int main(int argc,char**argv){
  P=atoi(argv[1]); int d=atoi(argv[2]); MAXLEN=atoi(argv[3]);
  for(int x=1;x<P;x++) for(int y=1;y<P;y++) if(x*y%P==1) INV[x]=y;
  St*s0=calloc(1,sizeof(St));
  /* L=0: a0=1, D[0][1]=1 ; L=1: a1=1 (D[1][1]=1). D[-1],D[-2] not needed since top=L/2+1 -> for L=0,1 top=1 */
  s0->a[0]=1; s0->D[0][0]=1; s0->D[0][1]=1; s0->a[1]=1; s0->D[1][0]=1; s0->D[1][1]=1;
  collect(s0,2,d);
  fprintf(stderr,"p=%d: %ld prefixes of length %d\n",P,npre,d);
  long done=0; double t0=omp_get_wtime(), tl=t0;
  #pragma omp parallel
  { St*s=calloc(1,sizeof(St)); memcpy(s,s0,sizeof(St));
    #pragma omp for schedule(dynamic,1) reduction(+:totalnodes)
    for(long q=0;q<npre;q++){
      for(int L=2;L<d;L++) push(s,L,pre[q][L]);
      long md=0; long nn=dfs(s,d,&md); totalnodes+=nn;
      #pragma omp atomic
      done++;
      if(omp_get_thread_num()==0 && omp_get_wtime()-tl>300){ tl=omp_get_wtime(); fprintf(stderr,"progress %ld/%ld prefixes, %.0fs, max %ld\n",done,npre,tl-t0,gmax); fflush(stderr);} 
    }
  }
  printf("RESULT p=%d search %s: max zero-free length %ld (normalised a0=a1=1), nodes %ld, time %.1fs\nbest: ",P,(gmax<MAXLEN?"COMPLETE":"HIT maxL"),gmax,totalnodes,omp_get_wtime()-t0);
  for(int j=0;j<gmax;j++) printf("%c","0123456789abcdefghijklmnopqrstuvwxyz"[best[j]]); printf("\n");
  return 0;
}
