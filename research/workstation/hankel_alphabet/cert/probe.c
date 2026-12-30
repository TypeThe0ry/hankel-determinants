/* H_i(n) mod m (m=p^2) for shifts i=2s+par, s<S, orders n=1..N, via Gaussian elimination over Z/m
   with 2x2 block pivots. leading minor of order k+1 = (prod of earlier pivot dets) * Schur entry.
   output: S rows of N bytes (value mod m; 255 = stuck/unknown). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int V[16]={169,169,117,32,323,271,326,326,169,169,271,323,323,271,117,23};
int main(int argc,char**argv){
  int m=atoi(argv[1]),p=atoi(argv[2]),par=atoi(argv[3]),S=atoi(argv[4]),N=atoi(argv[5]);
  long J=2L*S+2L*N+16; signed char*lam=malloc(J/4+16); int*A=malloc(J*sizeof(int));
  for(long k=0;k<J/4+12;k++){ if(k%2==0) lam[k]=((k/2)%2==0)?1:-1; else lam[k]=lam[(k-1)/2]; }
  for(long j=0;j<J;j++){ long r=j/4,pos=j%4; int c=(r%2==0)?(lam[r+1]==1?0:1):(lam[r+1]==1?2:3); A[j]=V[c*4+pos]%m; }
  int MI[256]; for(int x=0;x<m;x++){MI[x]=0; if(x%p==0) continue; for(int y=1;y<m;y++) if(x*y%m==1){MI[x]=y;break;}}
  unsigned char*out=malloc((size_t)S*N);
  #pragma omp parallel for schedule(dynamic,4)
  for(int s=0;s<S;s++){
    int i=2*s+par; int*M=malloc(sizeof(int)*N*N); unsigned char*o=out+(size_t)s*N;
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) M[r*N+c]=A[i+r+c];
    memset(o,255,N); int k=0; int pre=1;
    while(k<N){
      int sv=M[k*N+k]; o[k]=(unsigned char)((long)pre*sv%m);
      if(sv%p){ int inv=MI[sv];
        for(int r=k+1;r<N;r++){ int f=M[r*N+k]*inv%m; if(!f) continue;
          for(int c=k+1;c<N;c++){ int v=(M[r*N+c]-f*M[k*N+c])%m; M[r*N+c]=v<0?v+m:v; } }
        pre=(long)pre*sv%m; k++;
      } else {
        if(k+1>=N) break;
        int b=M[k*N+k+1], c=M[(k+1)*N+k+1]; int d=((sv*c-b*b)%m+m)%m;
        o[k+1]=(unsigned char)((long)pre*d%m);
        if(d%p){ int id=MI[d];
          for(int r=k+2;r<N;r++){ int x=M[r*N+k], y=M[r*N+k+1];
            int f1=(((x*c-y*b)%m+m)%m)*id%m, f2=(((y*sv-x*b)%m+m)%m)*id%m;
            if(!f1&&!f2) continue;
            for(int cc=k+2;cc<N;cc++){ int v=(M[r*N+cc]-f1*M[k*N+cc]-f2*M[(k+1)*N+cc])%m; M[r*N+cc]=v<0?v+m:v; } }
          pre=(long)pre*d%m; k+=2;
        } else { /* stuck: leave 255 beyond */ if(k+2<N) o[k+2]=255; break; }
      }
    }
    free(M);
  }
  FILE*f=fopen(argv[6],"wb"); fwrite(out,1,(size_t)S*N,f); fclose(f);
  return 0;
}
