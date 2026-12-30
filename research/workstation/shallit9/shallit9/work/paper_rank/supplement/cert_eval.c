// Template certificate (evaluation method): evaluate (D,E,F) at the b roots of x^b = r^b in F_p
// via the doubling recursion (D,E,F)_{i+1} = A(x^{2^i}) (D,E,F)_i, A(y)=[[y-1,1,0],[-1,0,1],[0,y,0]], start (1,2,3);
// then rank of the L x b matrix of degree-e monomials D^a E^b F^c at the points (Gaussian elimination mod p).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
static const u64 P=2013265921ULL; // 15*2^27+1
static u64 mm(u64 a,u64 b){return a*b%P;}
static u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mm(r,a);a=mm(a,a);e>>=1;}return r;}
static u64 sub(u64 a,u64 b){return a>=b?a-b:a+P-b;}
int main(int argc,char**argv){
  int b=atoi(argv[1]),e=atoi(argv[2]); u64 r=argc>3?strtoull(argv[3],0,10):7;
  int j=0; while((1<<j)<b) j++;
  u64 g=31; u64 z=pw(g,(P-1)/b); if(pw(z,b/2)==1){fprintf(stderr,"bad root\n");return 1;}
  int L=(e+1)*(e+2)/2;
  u64 *M=malloc((size_t)L*b*sizeof(u64));
  u64 w=r;
  for(int k=0;k<b;k++){
    u64 D=1,E=2,F=3,y=w;
    for(int i=0;i<j;i++){ u64 nD=(mm(sub(y,1),D)+E)%P, nE=sub(F,D), nF=mm(y,E); D=nD;E=nE;F=nF; y=mm(y,y);}
    if(argc>4) F=E;
    // monomials ordered by (a,bb) with c=e-a-bb
    u64 pD[512],pE[512],pF[512]; pD[0]=pE[0]=pF[0]=1;
    for(int t=1;t<=e;t++){pD[t]=mm(pD[t-1],D);pE[t]=mm(pE[t-1],E);pF[t]=mm(pF[t-1],F);}
    int row=0;
    for(int a=0;a<=e;a++)for(int bb=0;a+bb<=e;bb++){M[(size_t)row*b+k]=mm(mm(pD[a],pE[bb]),pF[e-a-bb]);row++;}
    w=mm(w,z);
  }
  // rank
  int rank=0;
  for(int c=0;c<b && rank<L;c++){
    int piv=-1; for(int i=rank;i<L;i++) if(M[(size_t)i*b+c]){piv=i;break;}
    if(piv<0) continue;
    if(piv!=rank) for(int t=0;t<b;t++){u64 x=M[(size_t)piv*b+t];M[(size_t)piv*b+t]=M[(size_t)rank*b+t];M[(size_t)rank*b+t]=x;}
    u64 inv=pw(M[(size_t)rank*b+c],P-2);
    for(int t=c;t<b;t++) M[(size_t)rank*b+t]=mm(M[(size_t)rank*b+t],inv);
    #pragma omp parallel for schedule(static)
    for(int i=rank+1;i<L;i++){ u64 f=M[(size_t)i*b+c]; if(!f) continue;
      u64 *ri=M+(size_t)i*b, *rp=M+(size_t)rank*b;
      for(int t=c;t<b;t++) ri[t]=sub(ri[t],mm(f,rp[t])); }
    rank++;
  }
  printf("b %d e %d r %llu L %d rank %d %s\n",b,e,(unsigned long long)r,L,rank,rank==L?"ok":"DEFICIENT");
  return 0;
}
