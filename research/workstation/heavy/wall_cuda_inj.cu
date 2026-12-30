// GPU port of wall.c (Shallit Problem 9): checks H_n(k) != 0 mod a prime for n<=N, k<=96n-145 (n<=5: k<500)
// via the Dodgson/Desnanot-Jacobi number-wall recurrence with batch inversion.
// Computational evidence only (not a proof). Build: nvcc -O3 -arch=sm_86 -DPRIME=1|2 wall_cuda.cu -o wall_cuda_pN
// PRIME=1: 2^61-1, PRIME=2: 2^62-57 (4611686018427387847)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <cuda_runtime.h>
typedef unsigned long long u64;
#ifndef PRIME
#define PRIME 1
#endif
#if PRIME==1
#define PMOD ((1ULL<<61)-1)
__device__ __forceinline__ u64 mulm(u64 a,u64 b){
  u64 lo=a*b, hi=__umul64hi(a,b);
  u64 r=(lo&PMOD)+((lo>>61)|(hi<<3));
  if(r>=PMOD) r-=PMOD;
  return r;
}
#else
#define PMOD (4611686018427387847ULL)
#define M62 ((1ULL<<62)-1)
__device__ __forceinline__ u64 mulm(u64 a,u64 b){
  u64 lo=a*b, hi=__umul64hi(a,b);
  u64 q=(hi<<2)|(lo>>62), r=lo&M62;                // t = q*2^62 + r, 2^62 = 57 mod P
  u64 mlo=57ULL*q, mhi=__umul64hi(57ULL,q);        // 57*q as 128 bit
  u64 q2=(mhi<<2)|(mlo>>62), r2=mlo&M62;
  u64 s=r+r2+57ULL*q2;                              // < 2^63
  s=(s&M62)+57ULL*(s>>62);                          // < 2^62+57
  if(s>=PMOD) s-=PMOD;
  if(s>=PMOD) s-=PMOD;
  return s;
}
#endif
__device__ __forceinline__ u64 subm(u64 a,u64 b){ return a>=b? a-b : a+PMOD-b; }
__device__ u64 powm(u64 a,u64 e){ u64 r=1; while(e){ if(e&1) r=mulm(r,a); a=mulm(a,a); e>>=1; } return r; }

#define CH 64   // elements per lane per tile; tile = 32*CH elements, lane handles k = base + j*32 + lane
// kernel A: cur[k] = (prev[k]prev[k+2]-prev[k+1]^2)*inv[k+2]; exclusive prefix products per lane-set -> pre; tot per thread
__global__ void kA(const u64* prev,u64* cur,const u64* inv,u64* pre,u64* tot,long nl,long need,long nstep,u64* zflag,u64* digest){
  long t=(long)blockIdx.x*blockDim.x+threadIdx.x;
  long w=t>>5; int lane=t&31;
  long base=w*32L*CH;
  if(base>=nl){ return; }
  u64 acc=1, dsum=0;
  for(int j=0;j<CH;j++){
    long k=base+(long)j*32+lane;
    if(k>=nl) break;
    u64 d=subm(mulm(prev[k],prev[k+2]),mulm(prev[k+1],prev[k+1]));
    u64 c=mulm(d,inv[k+2]); if(nstep==INJ_N && k==INJ_K) c=0;
    cur[k]=c; pre[k]=acc; dsum+=c;
    if(c==0){ atomicMin(zflag, ((u64)nstep<<40)|(u64)(k<need?k:(1ULL<<39)|k)); }
    else acc=mulm(acc,c);
  }
  tot[t]=acc;
  atomicAdd(digest,dsum);
}
__global__ void kB(const u64* cur,const u64* pre,const u64* tot,u64* invC,long nl){
  long t=(long)blockIdx.x*blockDim.x+threadIdx.x;
  long w=t>>5; int lane=t&31;
  long base=w*32L*CH;
  if(base>=nl) return;
  u64 iv=powm(tot[t],PMOD-2);
  int jmax=CH-1;
  for(int j=jmax;j>=0;j--){
    long k=base+(long)j*32+lane;
    if(k>=nl) continue;
    invC[k]=mulm(iv,pre[k]);
    u64 c=cur[k];
    if(c!=0) iv=mulm(iv,c);
  }
}
__global__ void kInitInv(const u64* a,u64* invA,long L){
  long k=(long)blockIdx.x*blockDim.x+threadIdx.x; if(k<L) invA[k]=powm(a[k],PMOD-2);
}
#define CK(x) do{ cudaError_t e=(x); if(e!=cudaSuccess){ fprintf(stderr,"CUDA error %s at %d\n",cudaGetErrorString(e),__LINE__); exit(9);} }while(0)

int main(int argc,char**argv){
  long N=atol(argv[1]);
  const char* ckpath=argc>2?argv[2]:"ckpt.bin";
  long CKEVERY=argc>3?atol(argv[3]):65536;
  long DIG=argc>4?atol(argv[4]):0;     // digest print every step if 1 (debug), else only on progress lines
  long M=1; long K=98*N+400; while(M<K+2) M<<=1;
  long L=K+2*N+4; if(M<L) M=L+8;
  // sequence a via substitution 1->12,2->23,3->14,4->32 (length doubles); generate on host
  unsigned char*a8=(unsigned char*)malloc(M+1); a8[0]=1; long len=1;
  while(len<M){ for(long i=0;i<len;i++){ unsigned char x=a8[i],u,v; switch(x){case 1:u=1;v=2;break;case 2:u=2;v=3;break;case 3:u=1;v=4;break;default:u=3;v=2;}
      if(2*i+1<M+1){a8[2*i]=u;a8[2*i+1]=v;} } len*=2; if(len>M) break; }
  size_t B=(size_t)L*8;
  u64 *prev,*cur,*inv,*pp,*invA,*invC,*pre,*d_a;
  CK(cudaMalloc(&prev,B)); CK(cudaMalloc(&cur,B)); CK(cudaMalloc(&inv,B)); CK(cudaMalloc(&pp,B));
  CK(cudaMalloc(&invA,B)); CK(cudaMalloc(&invC,B)); CK(cudaMalloc(&pre,B)); CK(cudaMalloc(&d_a,B));
  long maxT=((L+32L*CH-1)/(32L*CH))*32; u64* tot; CK(cudaMalloc(&tot,(size_t)maxT*8));
  u64 *zflag,*digest; CK(cudaMalloc(&zflag,8)); CK(cudaMalloc(&digest,8));
  u64* h=(u64*)malloc(B);
  long n0=1, rl=L;
  FILE*f=fopen(ckpath,"rb");
  if(f){ long hd[3]; if(fread(hd,8,3,f)==3 && hd[1]==L){ n0=hd[0]; rl=hd[2];
      long ok=1; u64* arr[4]={prev,pp,inv,invA};
      for(int i=0;i<4&&ok;i++){ if(fread(h,8,L,f)!=(size_t)L){ok=0;break;} CK(cudaMemcpy(arr[i],h,B,cudaMemcpyHostToDevice)); }
      if(ok){ printf("resumed at n=%ld\n",n0); fflush(stdout);} else { n0=1; rl=L; }
    } fclose(f); }
  if(n0==1){
    for(long k=0;k<L;k++) h[k]=a8[k];
    CK(cudaMemcpy(prev,h,B,cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_a,h,B,cudaMemcpyHostToDevice));
    for(long k=0;k<L;k++) h[k]=1;
    CK(cudaMemcpy(pp,h,B,cudaMemcpyHostToDevice)); CK(cudaMemcpy(inv,h,B,cudaMemcpyHostToDevice));
    kInitInv<<<(L+255)/256,256>>>(d_a,invA,L); CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
  }
  CK(cudaFree(d_a));
  u64 ones=~0ULL; CK(cudaMemcpy(zflag,&ones,8,cudaMemcpyHostToDevice));
  struct timespec t0; clock_gettime(CLOCK_MONOTONIC,&t0);
  for(long n=n0;n<N;n++){
    long nl=rl-2;
    long need=96*(n+1)-145; if(need<500) need=500; if(need>nl) need=nl;
    long tiles=(nl+32L*CH-1)/(32L*CH); long thr=tiles*32;
    u64 z0=0; CK(cudaMemcpy(digest,&z0,8,cudaMemcpyHostToDevice));
    kA<<<(thr+127)/128,128>>>(prev,cur,inv,pre,tot,nl,need,n+1,zflag,digest);
    kB<<<(thr+127)/128,128>>>(cur,pre,tot,invC,nl);
    u64*tmp=pp; pp=prev; prev=cur; cur=tmp; tmp=inv; inv=invA; invA=invC; invC=tmp; rl=nl;
    int report=((n+1)%1024==0)||(n+1==N)||DIG;
    int ckp=((n+1)%CKEVERY==0);
    if(report||ckp||((n+1)%64==0)){
      CK(cudaDeviceSynchronize());
      u64 zf; CK(cudaMemcpy(&zf,zflag,8,cudaMemcpyDeviceToHost));
      if(zf!=~0ULL){ long zn=(long)(zf>>40); u64 zk=zf&((1ULL<<40)-1); int ext=(zk>>39)&1; zk&=((1ULL<<39)-1);
        printf("ZERO %s at n=%ld k=%llu (prime %d)\n",ext?"in extension region":"IN REQUIRED RANGE",zn,(unsigned long long)zk,PRIME); fflush(stdout); return ext?2:1; }
      if(report){ u64 dg; CK(cudaMemcpy(&dg,digest,8,cudaMemcpyDeviceToHost));
        struct timespec t1; clock_gettime(CLOCK_MONOTONIC,&t1); double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
        printf("n=%ld ok digest=%llu (%.1fs)\n",n+1,(unsigned long long)dg,el); fflush(stdout); }
    }
    if(ckp && n+1<N){
      FILE*g=fopen("ckpt.tmp","wb"); long hd[3]={n+1,L,rl}; fwrite(hd,8,3,g);
      u64* arr[4]={prev,pp,inv,invA};
      for(int i=0;i<4;i++){ CK(cudaMemcpy(h,arr[i],B,cudaMemcpyDeviceToHost)); fwrite(h,8,L,g); }
      fclose(g); rename("ckpt.tmp",ckpath);
    }
  }
  printf("DONE N=%ld all H_n(k)!=0 mod prime %d (n<=N, k<=96n-145; n<=5: k<500)\n",N,PRIME); fflush(stdout);
  return 0;
}
