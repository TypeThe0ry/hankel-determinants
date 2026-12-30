// witness-prime scan. usage: wit nlo nhi nprimes fullmaskmax
// for each n in [nlo,nhi]: enumerate distinct windows of length 2n-1, per window: wit=smallest prime among first nprimes with H_n!=0.
// also for n<=fullmaskmax: zero mask over first 16 primes -> per-prime zero counts, joint structure.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>
typedef uint64_t u64;
static int *U; static long L;
static int PR[2000]; static int NP;
static int gen(long len){U=malloc(sizeof(int)*len);for(long i=0;i<len;i++){int s=1,nb=0;long t=i;while(t){nb++;t>>=1;}
 static const int M[5][2]={{0,0},{1,2},{2,3},{1,4},{3,2}};for(int b=nb-1;b>=0;b--)s=M[s][(i>>b)&1];U[i]=s;}return 0;}
static inline u64 inv(u64 a,u64 p){u64 r=1,e=p-2;a%=p;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
// Euclid test: nonzero Hankel det mod p? seq s[0..2n-2]
static int nonzero(const int*s,int n,u64 p,u64*a,u64*b){
 int m=2*n-1; // a=x^m, b=S(x)=sum s_i x^{m-1-i}
 // arrays of coefficient index = degree
 for(int i=0;i<=m;i++)a[i]=0; a[m]=1;
 for(int i=0;i<m;i++)b[i]=s[i]%p; b[m]=0;
 int da=m,db=-1;for(int i=m-1;i>=0;i--)if(b[i]){db=i;break;}
 while(db>=n){
  // a = a mod b
  u64 ib=inv(b[db],p);
  for(int d=da;d>=db;d--){ if(a[d]==0)continue; u64 q=a[d]*ib%p; u64 mq=p-q; for(int j=0;j<=db;j++)a[d-db+j]=(a[d-db+j]+mq*b[j])%p; }
  int dr=-1;for(int i=db-1;i>=0;i--)if(a[i]){dr=i;break;}
  // swap: a<-b, b<-rem
  u64*t=a;a=b;b=t; da=db; db=dr; // careful: b now holds old a (remainder in low coefficients, higher zero)
  for(int i=db+1;i<=da&&i<=m;i++) b[i]=0;
  if(db<0)return 0;
 }
 return db==n-1;
}
static int cmpu(const void*x,const void*y){u64 a=*(u64*)x,b=*(u64*)y;return a<b?-1:a>b;}
typedef struct{u64 h;long k;}HK;
static int cmphk(const void*x,const void*y){const HK*a=x,*b=y;return a->h<b->h?-1:a->h>b->h;}

int main(int c,char**v){int mode=atoi(v[1]);
 NP=0;for(int q=2;NP<2000;q++){int ok=1;for(int d=2;d*d<=q;d++)if(q%d==0){ok=0;break;}if(ok)PR[NP++]=q;}
 L=1<<22;gen(L);
 if(mode==1){ // mode1 n K p : print zero flags k<K as string of 0/1
  int n=atoi(v[2]);long K=atol(v[3]);u64 p=atoll(v[4]);
  char*f=malloc(K+1);
  #pragma omp parallel
  {u64*a=malloc(8*(2*n+2)),*b=malloc(8*(2*n+2));
  #pragma omp for
  for(long k=0;k<K;k++)f[k]=nonzero(U+k,n,p,a,b)?'1':'0';}
  f[K]=0;puts(f);return 0;}
 // mode0 nlo nhi nprimes : per n, per prime zero-window counts among distinct windows
 int nlo=atoi(v[2]),nhi=atoi(v[3]),npr=atoi(v[4]);
 u64*Hh=malloc(8*(L+1)),*pw=malloc(8*(L+1));const u64 B=0x9E3779B97F4A7C15ULL|1;Hh[0]=0;pw[0]=1;
 for(long i=0;i<L;i++){Hh[i+1]=Hh[i]*B+U[i];pw[i+1]=pw[i]*B;}
 for(int n=nlo;n<=nhi;n++){int m=2*n-1;long span=(long)256*n;if(span<20000)span=20000;
  HK*w=malloc(sizeof(HK)*span);for(long k=0;k<span;k++){w[k].h=Hh[k+m]-Hh[k]*pw[m];w[k].k=k;}
  qsort(w,span,sizeof(HK),cmphk);long nd=0;for(long i=0;i<span;i++)if(i==0||w[i].h!=w[i-1].h)w[nd++]=w[i];
  long*zc=calloc(npr,8);
  #pragma omp parallel
  {u64*a=malloc(8*(m+2)),*b=malloc(8*(m+2));
   #pragma omp for schedule(dynamic,16)
   for(long i=0;i<nd;i++)for(int t=0;t<npr;t++)if(!nonzero(U+w[i].k,n,PR[t],a,b)){
     #pragma omp atomic
     zc[t]++;}}
  printf("%d %ld",n,nd);for(int t=0;t<npr;t++)printf(" %ld",zc[t]);printf("\n");fflush(stdout);free(w);free(zc);}
}
