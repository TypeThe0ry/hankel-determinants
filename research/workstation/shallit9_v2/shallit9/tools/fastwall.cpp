// Fast number wall of OP9 sequence mod a ~2^61 prime via Desnanot-Jacobi, exact fallback (Gauss det) on zero divisor.
// usage: fastwall P NMAX KMAX [dump_n]  -> prints zeros (n,k) mod P and fallbacks; FNV hash of each row.
#include <bits/stdc++.h>
#include <omp.h>
typedef unsigned long long u64; typedef __uint128_t u128;
static u64 P;
static inline u64 mul(u64 a,u64 b){return (u128)a*b%P;}
static inline u64 sub(u64 a,u64 b){return a>=b?a-b:a+P-b;}
u64 pw(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;}
u64 detmod(std::vector<std::vector<u64>> m){int n=m.size();u64 d=1;for(int c=0;c<n;c++){int pv=-1;for(int r=c;r<n;r++)if(m[r][c]){pv=r;break;}if(pv<0)return 0;if(pv!=c){std::swap(m[c],m[pv]);d=sub(0,d);}d=mul(d,m[c][c]);u64 inv=pw(m[c][c],P-2);for(int r=c+1;r<n;r++){u64 f=mul(m[r][c],inv);if(f)for(int j=c;j<n;j++)m[r][j]=sub(m[r][j],mul(f,m[c][j]));}}return d;}
int main(int argc,char**argv){
  P=strtoull(argv[1],0,10); int NMAX=atoi(argv[2]); long KMAX=atol(argv[3]);
  long W=KMAX+2L*(NMAX+1)+2;
  std::vector<int> a(W); // morphism fixed point, letters 1..4
  {int M[5][2]={{0,0},{1,2},{2,3},{1,4},{3,2}}; a[0]=1; for(long i=1;i<W;i++){int s=1; int hb=63-__builtin_clzll(i); for(int b=hb;b>=0;b--) s=M[s][(i>>b)&1]; a[i]=s;}}
  std::vector<u64> av(W); for(long i=0;i<W;i++)av[i]=a[i]%P;
  std::vector<u64> prev(W,1),cur(av),nxt(W);
  long nzero=0,nfb=0;
  // H[1]=cur
  for(int k=0;k<=KMAX;k++) if(!cur[k]){printf("ZERO n=1 k=%d\n",k);nzero++;}
  for(int n=1;n<NMAX;n++){
    long len=W-2L*(n+1); if(len<KMAX+1) len=KMAX+1;
    // batch inverse of prev[k+2]
    long L=KMAX+2L*(NMAX-n-1)+1; std::vector<u64> pre(L+1),inv(L);
    pre[0]=1; std::vector<char> isz(L,0);
    for(long k=0;k<L;k++){u64 d=prev[k+2]; if(!d){isz[k]=1;d=1;} pre[k+1]=mul(pre[k],d);}
    u64 t=pw(pre[L],P-2);
    for(long k=L-1;k>=0;k--){u64 d=isz[k]?1:prev[k+2]; inv[k]=mul(t,pre[k]); t=mul(t,d);}
    std::vector<long> fb;
    #pragma omp parallel for schedule(static)
    for(long k=0;k<L;k++){
      if(isz[k]){
        #pragma omp critical
        fb.push_back(k);
      } else {
        u64 num=sub(mul(cur[k],cur[k+2]),mul(cur[k+1],cur[k+1]));
        nxt[k]=mul(num,inv[k]);
      }
    }
    for(long k:fb){int s=n+1; std::vector<std::vector<u64>> m(s,std::vector<u64>(s)); for(int i=0;i<s;i++)for(int j=0;j<s;j++)m[i][j]=av[k+i+j]; nxt[k]=detmod(m); nfb++;}
    for(long k=0;k<=KMAX;k++) if(!nxt[k]){printf("ZERO n=%d k=%ld\n",n+1,k);nzero++;}
    std::swap(prev,cur); std::swap(cur,nxt);
    if((n+1)%64==0){fprintf(stderr,"n=%d zeros=%ld fb=%ld\n",n+1,nzero,nfb);}
  }
  printf("DONE P=%llu NMAX=%d KMAX=%ld zeros=%ld fallbacks=%ld\n",P,NMAX,KMAX,nzero,nfb);
}
