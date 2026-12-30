#include "common.h"
#include <omp.h>
/* stage3 p parity jointRGS(16 digits) base(16 comma-separated residues mod p) cap
   Enumerate lifts mod p^2 constant on joint blocks: v_J = base_J + p*t_J, t of first block with
   nonzero base fixed to 0. Test H_i(n) != 0 mod p^2 for all i=parity mod 2, all n:
   window S: i<60,n<=15 ; window L: i<400,n<=45. Prints survivors of L (as 16 slot values mod p^2). */
int main(int argc,char**argv){
  init_slots(); int p=atoi(argv[1]), pi=atoi(argv[2]); const char*rgs=argv[3]; int cap=atoi(argv[5]);
  int m=p*p; int MI[1024]; make_inv(m,p,MI);
  int blk[16], base[16], J=0; for(int s=0;s<16;s++){ blk[s]=rgs[s]-'0'; if(blk[s]+1>J) J=blk[s]+1; }
  { char buf[256]; strcpy(buf,argv[4]); char*t=strtok(buf,","); for(int s=0;s<16;s++){ base[s]=atoi(t); t=strtok(NULL,","); } }
  int bb[8]; for(int s=0;s<16;s++) bb[blk[s]]=base[s];
  for(int s=0;s<16;s++) if(bb[blk[s]]!=base[s]){ fprintf(stderr,"base not constant on joint blocks\n"); return 1; }
  int fix=-1; for(int b=0;b<J;b++) if(bb[b]%p){fix=b;break;}
  long tot=1; for(int b=0;b<J;b++) if(b!=fix) tot*=p;
  long cS=0,cL=0;
  #pragma omp parallel for schedule(dynamic,64) reduction(+:cS,cL)
  for(long x=0;x<tot;x++){
    int v[8]; long y=x; for(int b=0;b<J;b++){ int t=0; if(b!=fix){ t=y%p; y/=p; } v[b]=(bb[b]+p*t)%m; }
    int map[16]; for(int s=0;s<16;s++) map[s]=v[blk[s]];
    int a[500]; for(int j=0;j<400+92;j++) a[j]=map[SLOT[j]];
    int ok=1;
    for(int i=pi;i<60&&ok;i+=2) ok=col_ok(a+i,15,m,p,MI);
    if(!ok) continue; cS++;
    for(int i=pi;i<150&&ok;i+=2) ok=col_ok(a+i,25,m,p,MI);
    for(int i=pi;i<400&&ok;i+=2) ok=col_ok(a+i,45,m,p,MI);
    if(!ok) continue; cL++;
    #pragma omp critical
    if(cL<=cap){ printf("LIFT p=%d parity=%d m=%d rgs=%s vals=",p,pi,m,rgs); for(int b=0;b<J;b++) printf("%d%c",v[b],b==J-1?' ':','); printf("slots="); for(int s=0;s<16;s++) printf("%d%c",map[s],s==15?'\n':','); fflush(stdout); }
  }
  printf("SUMMARY p=%d parity=%d rgs=%s base=%s lifts=%ld passS=%ld passL=%ld\n",p,pi,rgs,argv[4],tot,cS,cL);
  return 0;
}
