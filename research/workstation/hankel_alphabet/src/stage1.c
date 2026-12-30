#include "common.h"
#include <omp.h>
/* stage1 p parity bmin bmax outfile cap
   enumerate maps 16 slots -> F_p with exactly b blocks (bmin<=b<=bmax), distinct block values,
   normalised (first nonzero block value = 1). Keep maps whose mod-p wall on shifts i=parity mod 2
   is zero-free on n even or on n odd (window A: i<80,n<=8; B: i<80,n<=24; C: i<300,n<=40). */
static int P,PI,MI[1024];
static uint64_t *parts; static long nparts=0, capparts=0;
static void gen(int pos,int nb,int bmax,uint64_t code,int bmin){
  if(pos==16){ if(nb>=bmin){ if(nparts==capparts){capparts=capparts?capparts*2:1<<20; parts=realloc(parts,capparts*8);} parts[nparts++]=code|((uint64_t)nb<<40);} return; }
  for(int b=0;b<nb && b<bmax;b++) gen(pos+1,nb,bmax,code|((uint64_t)b<<(2*pos)),bmin);
  if(nb<bmax) gen(pos+1,nb+1,bmax,code|((uint64_t)nb<<(2*pos)),bmin);
}
/* returns flags: bit0 = even-n class alive, bit1 = odd-n alive */
static int test(const int *a,int I,int N,int flags){
  unsigned char z[NM+2];
  for(int i=PI;i<I;i+=2){ int reach; int r=col_zero(a+i,N,P,P,MI,z,&reach);
    if(r<0) return 0;
    for(int n=1;n<=reach;n++) if(z[n]) flags&= (n%2==0)?~1:~2;
    if(!flags) return 0; }
  return flags;
}
int main(int argc,char**argv){
  init_slots(); P=atoi(argv[1]); PI=atoi(argv[2]); int bmin=atoi(argv[3]), bmax=atoi(argv[4]);
  const char*outf=argv[5]; long cap=atol(argv[6]);
  make_inv(P,P,MI);
  if(getenv("FIXRGS")){ const char*r=getenv("FIXRGS"); uint64_t code=0; int nb=0;
    for(int s2=0;s2<16;s2++){ int b=r[s2]-'0'; code|=(uint64_t)b<<(2*s2); if(b+1>nb) nb=b+1; }
    parts=malloc(8); parts[0]=code|((uint64_t)nb<<40); nparts=1; if(nb>bmax){fprintf(stderr,"bmax too small\n");return 1;} }
  else gen(1,1,bmax,0,bmin); /* slot 0 in block 0 */
  /* value vectors */
  int nv[5]={0}; static int vals[5][1000000][4];
  for(int b=1;b<=bmax;b++){
    int v[4]; long tot=1; for(int t=0;t<b;t++) tot*=P;
    for(long x=0;x<tot;x++){ long y=x; for(int t=0;t<b;t++){v[t]=y%P;y/=P;}
      int ok=1; for(int s=0;s<b&&ok;s++) for(int t=s+1;t<b;t++) if(v[s]==v[t]) ok=0;
      int fnz=-1; for(int t=0;t<b;t++) if(v[t]){fnz=v[t];break;}
      if(!ok||fnz!=1) continue; memcpy(vals[b][nv[b]++],v,sizeof v); }
  }
  long total=0; for(long q=0;q<nparts;q++) total+=nv[parts[q]>>40];
  fprintf(stderr,"p=%d parity=%d blocks %d..%d: %ld partitions, %ld maps\n",P,PI,bmin,bmax,nparts,total);
  FILE*fo=fopen(outf,"w"); long cA=0,cB=0,cC=0,written=0; long cCe=0,cCo=0;
  double t0=omp_get_wtime();
  #pragma omp parallel for schedule(dynamic,256) reduction(+:cA,cB,cC,cCe,cCo)
  for(long q=0;q<nparts;q++){
    uint64_t code=parts[q]; int b=code>>40; int blk[16];
    for(int s=0;s<16;s++) blk[s]=(code>>(2*s))&3;
    int a[400];
    for(int t=0;t<nv[b];t++){
      int map[16]; for(int s=0;s<16;s++) map[s]=vals[b][t][blk[s]];
      for(int j=0;j<80+18;j++) a[j]=map[SLOT[j]];
      int f=test(a,80,8,3); if(!f) continue; cA++;
      for(int j=80+18;j<80+50;j++) a[j]=map[SLOT[j]];
      f=test(a,80,24,f); if(!f) continue; cB++;
      for(int j=80+50;j<300+82;j++) a[j]=map[SLOT[j]];
      f=test(a,300,40,f); if(!f) continue; cC++; if(f&1)cCe++; if(f&2)cCo++;
      #pragma omp critical
      { if(written<cap){ fprintf(fo,"%d %d %d ",P,PI,b); for(int s=0;s<16;s++) fprintf(fo,"%d",blk[s]);
          fprintf(fo," "); for(int u=0;u<b;u++) fprintf(fo,"%d%c",vals[b][t][u],u==b-1?' ':','); 
          fprintf(fo,"%s\n", f==3?"EO":(f==1?"E":"O")); written++; } }
    }
  }
  fclose(fo);
  printf("RESULT p=%d parity=%d blocks=%d..%d maps=%ld passA=%ld passB=%ld passC=%ld (Eclass %ld, Oclass %ld) written=%ld time=%.1fs\n",P,PI,bmin,bmax,total,cA,cB,cC,cCe,cCo,written,omp_get_wtime()-t0);
  return 0;
}
