#ifndef COMMON_H
#define COMMON_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define JMAX 70000
static int SLOT[JMAX];
static void init_slots(void){
  static signed char lam[JMAX/4+8];
  int L = JMAX/4+4;
  for(int k=0;k<L;k++){ if(k%2==0) lam[k] = ((k/2)%2==0)?1:-1; else lam[k]=lam[(k-1)/2]; }
  for(int j=0;j<JMAX;j++){ int r=j/4,pos=j%4; int c=(r%2==0)?(lam[r+1]==1?0:1):(lam[r+1]==1?2:3); SLOT[j]=c*4+pos; }
}
/* inverse table mod m (0 for non-units) */
static void make_inv(int m,int p,int *MI){
  for(int x=0;x<m;x++){ MI[x]=0; if(x%p==0) continue; for(int y=1;y<m;y++) if((x*y)%m==1){MI[x]=y;break;} }
}
#define NM 64
/* Leading principal minors of Hankel(a[r+c]) 0<=r,c<N over Z/m (m=p or p^2).
   z[n]=1 iff H(n)==0 mod m, n=1..reach. Returns 0 if completed (reach=N),
   -1 if stuck (two consecutive minors divisible by p). */
static int col_zero(const int *a,int N,int m,int p,const int *MI,unsigned char *z,int *reach){
  int M[NM][NM];
  for(int r=0;r<N;r++) for(int c=r;c<N;c++){ M[r][c]=M[c][r]=a[r+c]; }
  int k=0;
  while(k<N){
    int s=M[k][k];
    if(s%p){
      z[k+1]=0; int inv=MI[s];
      for(int r=k+1;r<N;r++){ int f=(M[r][k]*inv)%m; if(!f) continue;
        for(int c=k+1;c<N;c++){ int v=(M[r][c]-f*M[k][c])%m; M[r][c]=v<0?v+m:v; } }
      k++;
    } else {
      z[k+1]=(s==0);
      if(k+1>=N){ *reach=N; return 0; }
      int b=M[k][k+1], c=M[k+1][k+1];
      int d=((s*c-b*b)%m+m)%m;
      if(d%p==0){ z[k+2]=(d==0); *reach=k+2; return -1; }
      z[k+2]=0; int id=MI[d];
      for(int r=k+2;r<N;r++){ int x=M[r][k], y=M[r][k+1];
        int f1=(((x*c-y*b)%m+m)%m)*id%m, f2=(((y*s-x*b)%m+m)%m)*id%m;
        if(!f1&&!f2) continue;
        for(int cc=k+2;cc<N;cc++){ int v=(M[r][cc]-f1*M[k][cc]-f2*M[k+1][cc])%m; M[r][cc]=v<0?v+m:v; } }
      k+=2;
    }
  }
  *reach=N; return 0;
}

/* 1 iff all leading minors H(1..N) nonzero mod m (early exit) */
static int col_ok(const int *a,int N,int m,int p,const int *MI){
  int M[NM][NM];
  for(int r=0;r<N;r++) for(int c=r;c<N;c++){ M[r][c]=M[c][r]=a[r+c]; }
  int k=0;
  while(k<N){
    int s=M[k][k];
    if(s%p){ int inv=MI[s];
      for(int r=k+1;r<N;r++){ int f=(M[r][k]*inv)%m; if(!f) continue;
        for(int c=k+1;c<N;c++){ int v=(M[r][c]-f*M[k][c])%m; M[r][c]=v<0?v+m:v; } }
      k++;
    } else {
      if(s==0) return 0;
      if(k+1>=N) return 1;
      int b=M[k][k+1], c=M[k+1][k+1];
      int d=((s*c-b*b)%m+m)%m;
      if(d%p==0) return 0; /* conservative: stuck counts as failure */
      int id=MI[d];
      for(int r=k+2;r<N;r++){ int x=M[r][k], y=M[r][k+1];
        int f1=(((x*c-y*b)%m+m)%m)*id%m, f2=(((y*s-x*b)%m+m)%m)*id%m;
        if(!f1&&!f2) continue;
        for(int cc=k+2;cc<N;cc++){ int v=(M[r][cc]-f1*M[k][cc]-f2*M[k+1][cc])%m; M[r][cc]=v<0?v+m:v; } }
      k+=2;
    }
  }
  return 1;
}
#endif
