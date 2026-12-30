#include "common.h"
#include <omp.h>
/* partner p parity rgs : maps constant on the blocks of rgs (values arbitrary in F_p, up to scaling),
   class-zero-free mod p (windows A..D), then lifts mod p^2 constant on blocks, all n nonzero
   (windows (60,15),(150,25),(400,45),(3000,63)). Prints PARTNER lines for passing lifts. */
static int P,PI,MI[1024],MI2[1024];
static int cls_test(const int*a,int I,int N,int flags){ unsigned char z[NM+2];
  for(int i=PI;i<I;i+=2){ int reach; if(col_zero(a+i,N,P,P,MI,z,&reach)<0) return 0;
    for(int n=1;n<=reach;n++) if(z[n]) flags&=(n%2==0)?~1:~2; if(!flags) return 0; } return flags; }
static int all_test(const int*a,int I,int N){ for(int i=PI;i<I;i+=2) if(!col_ok(a+i,N,P*P,P,MI2)) return 0; return 1; }
int main(int argc,char**argv){
  init_slots(); P=atoi(argv[1]); PI=atoi(argv[2]); const char*rg=argv[3]; int m=P*P;
  make_inv(P,P,MI); make_inv(m,P,MI2);
  int blk[16],B=0; for(int s=0;s<16;s++){blk[s]=rg[s]-'0'; if(blk[s]+1>B)B=blk[s]+1;}
  long tot=1; for(int b=0;b<B;b++) tot*=P;
  long nbase=0,nlift=0; static int a[3200];
  for(long x=0;x<tot;x++){
    int v[8]; long y=x; for(int b=0;b<B;b++){v[b]=y%P;y/=P;}
    int fnz=-1; for(int b=0;b<B;b++) if(v[b]){fnz=v[b];break;} if(fnz!=1) continue;
    int map[16]; for(int s=0;s<16;s++) map[s]=v[blk[s]];
    for(int j=0;j<98;j++) a[j]=map[SLOT[j]];
    int f=cls_test(a,80,8,3); if(!f) continue;
    for(int j=98;j<3128;j++) a[j]=map[SLOT[j]];
    f=cls_test(a,80,24,f); if(!f) continue; f=cls_test(a,300,40,f); if(!f) continue; f=cls_test(a,3000,63,f); if(!f) continue;
    nbase++;
    int fix=-1; for(int b=0;b<B;b++) if(v[b]){fix=b;break;}
    long lt=1; for(int b=0;b<B;b++) if(b!=fix) lt*=P;
    long good=0;
    #pragma omp parallel for schedule(dynamic,64) reduction(+:good)
    for(long z=0;z<lt;z++){ int w[8]; long yy=z; for(int b=0;b<B;b++){int t=0; if(b!=fix){t=yy%P;yy/=P;} w[b]=(v[b]+P*t)%m;}
      int mp[16]; for(int s=0;s<16;s++) mp[s]=w[blk[s]];
      int aa[3200]; for(int j=0;j<90;j++) aa[j]=mp[SLOT[j]];
      if(!all_test(aa,60,15)) continue;
      for(int j=90;j<3128;j++) aa[j]=mp[SLOT[j]];
      if(!all_test(aa,150,25)||!all_test(aa,400,45)||!all_test(aa,3000,63)) continue;
      good++;
      #pragma omp critical
      if(good<=3){ printf("PARTNER p=%d parity=%d rgs=%s base=",P,PI,rg); for(int b=0;b<B;b++) printf("%d%c",v[b],b==B-1?' ':','); printf("slots="); for(int s=0;s<16;s++) printf("%d%c",mp[s],s==15?'\n':','); fflush(stdout);} }
    printf("BASE p=%d parity=%d rgs=%s vals=",P,PI,rg); for(int b=0;b<B;b++) printf("%d%c",v[b],b==B-1?' ':','); printf("class=%s goodlifts=%ld/%ld\n",f==3?"EO":f==1?"E":"O",good,lt); fflush(stdout);
    nlift+=good;
  }
  printf("SUMMARY p=%d parity=%d rgs=%s bases=%ld goodlifts=%ld\n",P,PI,rg,nbase,nlift);
  return 0;
}
