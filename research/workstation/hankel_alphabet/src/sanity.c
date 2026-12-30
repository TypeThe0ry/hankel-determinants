#include "common.h"
/* usage: sanity m p parity imax nmax v0..v15 ; prints counts of zeros per n-parity */
int main(int argc,char**argv){
  init_slots(); int m=atoi(argv[1]),p=atoi(argv[2]),pi=atoi(argv[3]),I=atoi(argv[4]),N=atoi(argv[5]);
  int map[16]; for(int s=0;s<16;s++) map[s]=((atoi(argv[6+s])%m)+m)%m;
  int MI[1024]; make_inv(m,p,MI);
  static int a[JMAX]; for(int j=0;j<I+2*N+2;j++) a[j]=map[SLOT[j]];
  long ze=0,zo=0,stuck=0; int firstE=-1,firstO=-1;
  for(int i=pi;i<I;i+=2){ unsigned char z[NM+2]; int reach; int r=col_zero(a+i,N,m,p,MI,z,&reach);
    if(r<0){stuck++; printf("stuck i=%d reach=%d\n",i,reach);}
    for(int n=1;n<=reach;n++) if(z[n]){ if(n%2==0){ze++; if(firstE<0)firstE=i;} else {zo++; if(firstO<0)firstO=i;} }
  }
  printf("m=%d parity=%d I<%d N<=%d: zeros even-n %ld (first i %d), odd-n %ld (first i %d), stuck %ld\n",m,pi,I,N,ze,firstE,zo,firstO,stuck);
  return 0;
}
