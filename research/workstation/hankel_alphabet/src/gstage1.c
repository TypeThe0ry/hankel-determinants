/* gstage1 slotsfile p parity maxres outfile cap
   Generic stage 1: maps slots->F_p with <=maxres distinct residues (scaling-normalised: first nonzero
   value in assignment order = 1). DFS over slots in first-appearance order with prefix pruning on window
   (i<80, n<=24) for the class flags (E: even n zero-free, O: odd n zero-free); leaves re-checked on
   C (i<300,n<=40) and D (i<3000,n<=63). */
#include "common.h"
#include <omp.h>
static int J,S,P,PI,R,MI[1024]; static int *SEQ; static int ord[64],fpos[64],pref[64];
static long cap; static FILE*fo; static long cLeaf=0,cC=0,cD=0,written=0;
typedef struct{ int val[64]; int flags; int nd; int seen; int scaled; } St;
static int cls2(const int*a,int i0,int I,int N,int flags,int Pmax,int Pprev);
static int cls(const int*a,int i0,int I,int N,int flags,int Pmax){ return cls2(a,i0,I,N,flags,Pmax,-1); }
static int cls2(const int*a,int i0,int I,int N,int flags,int Pmax,int Pprev){ unsigned char z[NM+2];
  for(int i=i0;i<I;i+=2){ int n=N; if(Pmax>=0){ int nm=(Pmax-1-i)/2+1; if(nm<n) n=nm; } if(n<=0) continue;
    if(Pprev>=0){ int np=(Pprev-1-i)/2+1; if(np>N) np=N; if(np>=n) continue; }
    int reach; if(col_zero(a+i,n,P,P,MI,z,&reach)<0) return 0;
    for(int k=1;k<=reach;k++) if(z[k]) flags&=(k%2==0)?~1:~2; if(!flags) return 0; } return flags; }
static void leaf(St*s){
  static __thread int a[3400];
  for(int j=0;j<J;j++) a[j]=s->val[SEQ[j]];
  int f=s->flags;
  #pragma omp atomic
  cLeaf++;
  f=cls(a,PI,300,40,f,-1); if(!f) return;
  #pragma omp atomic
  cC++;
  f=cls(a,PI,3000,63,f,-1); if(!f) return;
  #pragma omp critical
  { cD++; if(written<cap){ fprintf(fo,"%d %d %s ",P,PI,f==3?"EO":f==1?"E":"O"); for(int t=0;t<S;t++) fprintf(fo,"%d%c",s->val[t],t==S-1?'\n':','); written++; fflush(fo);} }
}
static void dfs(St*s,int k,int d0,St*out,long*nout){
  if(k==S){ leaf(s); return; }
  if(out && k==d0){ out[(*nout)++]=*s; return; }
  int sl=ord[k];
  for(int v=0;v<P;v++){
    int newd=!((s->seen>>v)&1); if(s->nd+newd>R) continue;
    if(!s->scaled && v>1) continue;            /* first nonzero must be 1 */
    St t=*s; t.val[sl]=v; if(newd){t.seen|=1<<v;t.nd++;} if(v) t.scaled=1;
    /* prefix determined up to pref[k] */
    int Pm=pref[k]; int a[200]; int L=Pm<200?Pm:200;
    for(int j=0;j<L;j++) a[j]=t.val[SEQ[j]];
    int Lp=k?pref[k-1]:0; if(Lp>200)Lp=200; t.flags=cls2(a,PI,80,8,t.flags,L,Lp); if(!t.flags) continue; t.flags=cls2(a,PI,80,24,t.flags,L,Lp); if(!t.flags) continue;
    dfs(&t,k+1,d0,out,nout);
  }
}
int main(int argc,char**argv){
  init_slots(); FILE*f=fopen(argv[1],"r"); if(fscanf(f,"%d %d",&J,&S)!=2) return 1; SEQ=malloc(4*J); for(int j=0;j<J;j++) if(fscanf(f,"%d",&SEQ[j])!=1) return 1; fclose(f);
  P=atoi(argv[2]); PI=atoi(argv[3]); R=atoi(argv[4]); fo=fopen(argv[5],"w"); cap=atol(argv[6]); make_inv(P,P,MI);
  int seen[64]={0},k=0; for(int j=0;j<J&&k<S;j++) if(!seen[SEQ[j]]){seen[SEQ[j]]=1; ord[k]=SEQ[j]; fpos[k]=j; k++;}
  if(k<S){fprintf(stderr,"slots missing\n");return 1;}
  for(int t=0;t<S;t++) pref[t]=(t+1<S)?fpos[t+1]:J;
  St s0; memset(&s0,0,sizeof s0); s0.flags=3;
  int d0=S<8?S:6; St*buf=malloc(sizeof(St)*2000000); long nb=0;
  double t0=omp_get_wtime();
  dfs(&s0,0,d0,buf,&nb);
  #pragma omp parallel for schedule(dynamic,1)
  for(long q=0;q<nb;q++){ St t=buf[q]; dfs(&t,d0,-1,NULL,NULL); }
  printf("RESULT %s p=%d parity=%d maxres=%d slots=%d leaves=%ld passC=%ld passD=%ld time=%.1fs\n",argv[1],P,PI,R,S,cLeaf,cC,cD,omp_get_wtime()-t0);
  return 0;
}
