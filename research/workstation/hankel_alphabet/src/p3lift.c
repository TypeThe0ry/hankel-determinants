#include "common.h"
#include <omp.h>
/* p3lift parity basesfile maxvals cap : all mod-9 slot maps reducing to a listed mod-3 base,
   with <= maxvals distinct values, zero-free mod 9 for all n on shifts of given parity
   (windows (60,15),(150,25),(400,45)); survivors re-screened at (3000,63). */
int main(int argc,char**argv){
  init_slots(); int pi=atoi(argv[1]); int maxv=atoi(argv[3]); long cap=atol(argv[4]);
  int m=9,p=3,MI[16]; make_inv(m,p,MI);
  int bases[200][16],nb=0; FILE*f=fopen(argv[2],"r"); char line[256];
  while(fgets(line,256,f)){ int P,PI,b; char rg[32],vals[64],cls[8];
    if(sscanf(line,"%d %d %d %s %s %s",&P,&PI,&b,rg,vals,cls)!=6||PI!=pi) continue;
    int v[4]={0},k=0; char*t=strtok(vals,","); while(t){v[k++]=atoi(t);t=strtok(NULL,",");}
    for(int s=0;s<16;s++) bases[nb][s]=v[rg[s]-'0']; nb++; }
  fprintf(stderr,"%d bases\n",nb);
  long cnt[17]={0}, tested=0;
  for(int q=0;q<nb;q++){
    int fix=-1; for(int s=0;s<16;s++) if(bases[q][s]){fix=s;break;}
    #pragma omp parallel for schedule(dynamic,1024) reduction(+:tested)
    for(long x=0;x<14348907L;x++){ /* 3^15 */
      int map[16]; long y=x; int seen=0,nd=0;
      for(int s=0;s<16;s++){ int t=0; if(s!=fix){t=y%3;y/=3;} map[s]=bases[q][s]+3*t; if(!(seen>>map[s]&1)){seen|=1<<map[s];nd++;} }
      if(nd>maxv) continue;
      tested++;
      int a[3200]; for(int j=0;j<60+30;j++) a[j]=map[SLOT[j]];
      int ok=1;
      for(int i=pi;i<60&&ok;i+=2) ok=col_ok(a+i,15,m,p,MI);
      if(!ok) continue;
      for(int j=90;j<400+92;j++) a[j]=map[SLOT[j]];
      for(int i=pi;i<150&&ok;i+=2) ok=col_ok(a+i,25,m,p,MI);
      for(int i=pi;i<400&&ok;i+=2) ok=col_ok(a+i,45,m,p,MI);
      if(!ok) continue;
      for(int j=492;j<3000+128;j++) a[j]=map[SLOT[j]];
      for(int i=pi;i<3000&&ok;i+=2) ok=col_ok(a+i,63,m,p,MI);
      if(!ok) continue;
      #pragma omp critical
      { cnt[nd]++; if(cnt[nd]<=cap){ printf("P3LIFT parity=%d nd=%d slots=",pi,nd); for(int s=0;s<16;s++) printf("%d%c",map[s],s==15?'\n':','); fflush(stdout);} }
    }
  }
  printf("SUMMARY parity=%d maxvals=%d tested=%ld",pi,maxv,tested); for(int d=1;d<=maxv;d++) printf(" nd%d=%ld",d,cnt[d]); printf("\n");
  return 0;
}
