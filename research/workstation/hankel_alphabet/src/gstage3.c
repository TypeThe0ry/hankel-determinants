/* gstage3 slotsfile p parity joint(comma S) base(comma S) cap : lifts mod p^2 constant on joint blocks */
#include "common.h"
#include <omp.h>
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int J,S; if(fscanf(f,"%d %d",&J,&S)!=2) return 1; int*SEQ=malloc(4*J); for(int j=0;j<J;j++) if(fscanf(f,"%d",&SEQ[j])!=1) return 1;
  int p=atoi(argv[2]),pi=atoi(argv[3]),cap=atoi(argv[6]),m=p*p,MI[1024]; make_inv(m,p,MI);
  int blk[64],base[64],B=0; char b1[512],b2[512]; strcpy(b1,argv[4]); strcpy(b2,argv[5]);
  char*t=strtok(b1,","); for(int s=0;s<S;s++){blk[s]=atoi(t);t=strtok(NULL,","); if(blk[s]+1>B)B=blk[s]+1;}
  t=strtok(b2,","); for(int s=0;s<S;s++){base[s]=atoi(t);t=strtok(NULL,",");}
  int bb[16]; for(int s=0;s<S;s++) bb[blk[s]]=base[s];
  int fix=-1; for(int b=0;b<B;b++) if(bb[b]%p){fix=b;break;}
  long tot=1; for(int b=0;b<B;b++) if(b!=fix) tot*=p;
  long cS=0,cL=0;
  #pragma omp parallel for schedule(dynamic,64) reduction(+:cS,cL)
  for(long x=0;x<tot;x++){ int v[16]; long y=x; for(int b=0;b<B;b++){int tt=0; if(b!=fix){tt=y%p;y/=p;} v[b]=(bb[b]+p*tt)%m;}
    int a[3200]; for(int j=0;j<3130;j++) a[j]=v[blk[SEQ[j]]];
    int ok=1; for(int i=pi;i<60&&ok;i+=2) ok=col_ok(a+i,15,m,p,MI); if(!ok) continue; cS++;
    for(int i=pi;i<150&&ok;i+=2) ok=col_ok(a+i,25,m,p,MI);
    for(int i=pi;i<400&&ok;i+=2) ok=col_ok(a+i,45,m,p,MI);
    for(int i=pi;i<3000&&ok;i+=2) ok=col_ok(a+i,63,m,p,MI);
    if(!ok) continue; cL++;
    #pragma omp critical
    if(cL<=cap){ printf("GLIFT p=%d parity=%d slots=",p,pi); for(int s=0;s<S;s++) printf("%d%c",v[blk[s]],s==S-1?'\n':','); fflush(stdout);} }
  printf("GSUMMARY %s p=%d parity=%d joint=%s base=%s lifts=%ld passS=%ld passL=%ld\n",argv[1],p,pi,argv[4],argv[5],tot,cS,cL);
  return 0; }
