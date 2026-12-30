#include "common.h"
/* seqzero m p I N < seq : zero counts of H_i(n) mod m by (i mod 3) and (n mod 2) */
int main(int argc,char**argv){ int m=atoi(argv[1]),p=atoi(argv[2]),I=atoi(argv[3]),N=atoi(argv[4]); static int a[20000]; int L=0,x;
  while(L<20000&&scanf("%d",&x)==1) a[L++]=((x%m)+m)%m;
  int MI[1024]; make_inv(m,p,MI); long z[3][2]={{0}},st[3]={0};
  for(int i=0;i<I;i++){ unsigned char zz[NM+2]; int reach; if(col_zero(a+i,N,m,p,MI,zz,&reach)<0) st[i%3]++; for(int n=1;n<=reach;n++) if(zz[n]) z[i%3][n%2]++; }
  for(int r=0;r<3;r++) printf("i%%3=%d: zeros n-even %ld n-odd %ld stuck %ld; ",r,z[r][0],z[r][1],st[r]); printf("\n"); return 0; }
