/* dbl_modp candfile : per line "id kappa f0 f1 ... f_{L-1}" ; for p in 3,7,11,19,23 (inert in Z[i]):
   (i) z_k(m)=det Hankel(f+i*kappa) nonzero mod p, k<3000, m<=63
   (ii) Re(z_k(m) conj z_{k+1}(m)) and Re(z_k(m+1) conj z_{k+1}(m)) nonzero mod p
   (iii) delta=f_{j+1}-f_j: zero-free classes (shift parity, n parity) mod p and mod p^2 */
#include "common.h"
#include <omp.h>
#define K 3000
#define MM 63
typedef struct{int a,b;} G; static int P;
static inline G gm(G x,G y){ G r={ ((x.a*y.a - x.b*y.b)%P+P)%P, ((x.a*y.b + x.b*y.a)%P+P)%P }; return r; }
static inline G gs(G x,G y){ G r={(x.a-y.a+P)%P,(x.b-y.b+P)%P}; return r; }
static int INV[64];
static inline G ginv(G x){ int n=(x.a*x.a+x.b*x.b)%P; int ni=INV[n]; G r={x.a*ni%P, (P-x.b)%P*ni%P}; return r; }
/* minors z[m], m=1..MM of Hankel(g[k+..]); returns first m with zero (0 if none) */
static int gcol(const G*g,G*z){ G M[MM][MM]; for(int r=0;r<MM;r++) for(int c=0;c<MM;c++) M[r][c]=g[r+c];
  G d={1,0};
  for(int k=0;k<MM;k++){ G s=M[k][k]; if(!s.a&&!s.b) return k+1; d=gm(d,s); z[k+1]=d; G is=ginv(s);
    for(int r=k+1;r<MM;r++){ G fct=gm(M[r][k],is); if(!fct.a&&!fct.b) continue; for(int c=k+1;c<MM;c++) M[r][c]=gs(M[r][c],gm(fct,M[k][c])); } }
  return 0; }
int main(int argc,char**argv){
  init_slots(); FILE*f=fopen(argv[1],"r"); char id[128]; int kap; static int fv[3300];
  int primes[5]={3,7,11,19,23};
  while(fscanf(f,"%127s %d",id,&kap)==2){
    int L=K+2*MM+2; for(int j=0;j<3200;j++) if(fscanf(f,"%d",&fv[j])!=1) return 1;
    printf("%s kappa=%d",id,kap);
    for(int pi_=0;pi_<5;pi_++){ P=primes[pi_]; for(int x=1;x<P;x++) for(int y=1;y<P;y++) if(x*y%P==1) INV[x]=y;
      G g[3300]; for(int j=0;j<L;j++){ g[j].a=((fv[j]%P)+P)%P; g[j].b=((kap%P)+P)%P; }
      static G Z[K+1][MM+2]; int zi_fail=0, firstk=-1;
      volatile int stop=0;
      #pragma omp parallel for schedule(dynamic,16) reduction(+:zi_fail)
      for(int k=0;k<K;k++){ if(stop) continue; G z[MM+2]; int r=gcol(g+k,z); if(r) stop=1; if(r){ zi_fail++; for(int m=1;m<=MM;m++) Z[k][m]=(G){0,0}; } else for(int m=1;m<=MM;m++) Z[k][m]=z[m]; Z[k][0]=(G){1,0}; }
      int o1=0,o2=0;
      if(!zi_fail) for(int k=0;k+1<K;k++) for(int m=1;m<MM;m++){
        G a=Z[k][m], b=Z[k+1][m]; if(((a.a*b.a + a.b*b.b)%P)==0) o1++;
        G c=Z[k][m+1]; if(((c.a*b.a + c.b*b.b)%P)==0) o2++; }
      /* (iii) delta classes mod p and p^2 */
      char cl[2][8]; for(int e=0;e<2;e++){ int m=e?P*P:P; int MI[1024]; make_inv(m,P,MI); int dl[3300]; for(int j=0;j+1<L;j++) dl[j]=(((fv[j+1]-fv[j])%m)+m)%m;
        int flags[2]={3,3}; unsigned char zz[NM+2];
        for(int i=0;i<K;i++){ int par=i&1; if(!flags[par]) continue; int reach; if(col_zero(dl+i,MM,m,P,MI,zz,&reach)<0){flags[par]=0;continue;}
          for(int n=1;n<=reach;n++) if(zz[n]) flags[par]&=(n%2==0)?~1:~2; }
        sprintf(cl[e],"%s%s%s%s",flags[0]&1?"0E":"",flags[0]&2?"0O":"",flags[1]&1?"1E":"",flags[1]&2?"1O":""); if(!cl[e][0]) strcpy(cl[e],"-"); }
      printf(" | p=%d zfail=%d orth=%d,%d dP=%s dP2=%s",P,zi_fail,o1,o2,cl[0],cl[1]);
    }
    printf("\n"); fflush(stdout);
  }
  return 0;
}
