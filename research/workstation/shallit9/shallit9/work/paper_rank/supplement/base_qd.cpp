#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmpxx.h>
#include <omp.h>
using U=uint64_t; using W=__uint128_t;
constexpr U P=UINT64_MAX-58;
void check(bool b,const char* s){ if(!b) throw std::runtime_error(s); }
struct Field {
 static U mul(U a,U b) {
    W x=W(a)*b, y=W(U(x>>64))*59+U(x);
    U t=U(y), z=t+59*U(y>>64);
    z+=z<t?59:0;
    return z>=P?z-P:z;
 }
 static U add(U a,U b){ U c=a+b; if(c<a) return c+59; return c>=P?c-P:c; }
 static U sub(U a,U b){ return a-b-(a<b?59:0); }
 static U pow(U a,U b){ U c=1; for(;b;b>>=1,a=mul(a,a))if(b&1)c=mul(c,a);return c; }
};
constexpr int image[4][2]={{1,2},{2,3},{1,4},{3,2}};
int digit(int a,unsigned r,int depth){ for(int j=depth-1;j>=0;--j)a=image[a-1][(r>>j)&1]; return a; }
std::set<std::pair<int,int>> language(){
 // Iterate the complete pair language of the finite prefixes, not all abstract pairs.
 std::set<std::pair<int,int>> s{{1,2}};
 while(true){
  std::set<std::pair<int,int>> t;
  for(auto [x,y]:s){ t.emplace(image[x-1][0],image[x-1][1]); t.emplace(image[y-1][0],image[y-1][1]); t.emplace(image[x-1][1],image[y-1][0]); }
  if(t==s)return s;
  s.swap(t);
 }
}
struct Run { std::string trail; std::vector<int> word; int targets; };
std::vector<Run> windows(int b,int depth){
 // Two actual factors whose edges partition the language. This also makes
 // upper-order extra cells legitimate factors rather than artificial joins.
 std::vector<Run> ans{{"423141",{},0},{"32122",{},0}};
 std::string prefix;
 for(int i=0;i<64;++i)prefix+=char('0'+digit(1,i,6));
 std::set<std::pair<int,int>> got;
 for(auto &r:ans){
  check(prefix.find(r.trail)!=std::string::npos,"walk not found in prefix");
  r.targets=int(r.trail.size()-1)*b;
  for(unsigned j=0;j+1<r.trail.size();++j)check(got.emplace(r.trail[j]-'0',r.trail[j+1]-'0').second,"repeated edge");
  for(char c:r.trail)for(int i=0;i<b;++i)r.word.push_back(digit(c-'0',i,depth));
 }
 check(got==language(),"edge cover does not equal actual pair language");
 return ans;
}
mpz_class exact(const std::vector<int>& a,int k,int n){
 if(!n)return 1;
 // Fraction-free elimination (only for exceptions / small calibration).
 std::vector<std::vector<mpz_class>> m(n,std::vector<mpz_class>(n));
 for(int i=0;i<n;++i)for(int j=0;j<n;++j)m[i][j]=a[k+i+j];
 int sign=1; mpz_class d=1;
 for(int j=0;j+1<n;++j){
  int r=j; while(r<n && m[r][j]==0)++r;
  if(r==n)return 0;
  if(r!=j){m[j].swap(m[r]);sign=-sign;}
  for(int i=j+1;i<n;++i)for(int l=j+1;l<n;++l){
   mpz_class v=m[j][j]*m[i][l]-m[i][j]*m[j][l];
   check(mpz_divisible_p(v.get_mpz_t(),d.get_mpz_t()),"noninteger exact division");
   mpz_divexact(m[i][l].get_mpz_t(),v.get_mpz_t(),d.get_mpz_t());
  }
  d=m[j][j];
 }
 return sign*m[n-1][n-1];
}
U residue(const mpz_class& z){return mpz_fdiv_ui(z.get_mpz_t(),P);}
void calibrate(){
 // Lucas primality criterion with complete factorization of P-1.
 const std::array<U,5> ps={2,11,137,547,5594472617641ULL};
 U rem=P-1;
 for(U f:ps){ check(rem%f==0,"bad prime factorization"); while(rem%f==0)rem/=f; for(U j=2;j<=f/j;++j)check(f%j!=0,"bad prime factor"); }
 check(rem==1 && Field::pow(2,P-1)==1,"bad primality witness");
 for(U f:ps)check(Field::pow(2,(P-1)/f)!=1,"bad Lucas witness");
 U s=177;
 for(int i=0;i<200000;++i){s^=s<<13;s^=s>>7;s^=s<<17;U a=s%P;s^=s<<13;s^=s>>7;s^=s<<17;U b=s%P;
  check(Field::mul(a,b)==W(a)*b%P && Field::add(a,b)==(W(a)+b)%P && Field::sub(a,b)==(W(a)+P-b)%P,"field calibration mismatch");
 }
 for(U a:{U(0),U(1),P-1,P-2,P/2})for(U b:{U(0),U(1),P-1,P-2,P/2})
  check(Field::mul(a,b)==W(a)*b%P && Field::add(a,b)==(W(a)+b)%P && Field::sub(a,b)==(W(a)+P-b)%P,"field boundary mismatch");
}
struct Counts { U target=0,aux=0,zeros=0; };
struct Result { std::vector<Counts> rows; int last_completed=0; };
Result verify(const Run& run,int nmax,int nt,bool audit,std::ostream& log){
 const int L=run.word.size(), S=run.targets;
 Result report{std::vector<Counts>(nmax+1)};
 report.rows[1]={U(S),U(L-S),0}; report.last_completed=1;
 std::vector<U> q[2], e[2]; for(auto* v:{q,e})for(int j=0;j<2;++j)v[j].resize(L);
 std::array<U,5> inv{}; for(int j=1;j<=4;++j)inv[j]=Field::pow(j,P-2);
 for(int k=0;k+1<L;++k)q[0][k]=Field::mul(run.word[k+1],inv[run.word[k]]);
 std::atomic<int> first_bad{0};
 std::atomic<bool> audit_error{false};
 // Per-block batching; each worker recomputes just one e value as a right halo.
 #pragma omp parallel num_threads(nt)
 {
 const int tid=omp_get_thread_num(), threads=omp_get_num_threads();
 constexpr int BATCH=2048;
 std::array<U,BATCH+1> pre{};
 for(int n=2;n<=nmax;++n){
  int old=n&1, now=old^1, len=L-2*(n-1), qlen=len-1;
  int first=int(int64_t(len)*tid/threads), end=int(int64_t(len)*(tid+1)/threads);
  auto E=[&](int k){return Field::add(e[old][k+1],Field::sub(q[old][k+1],q[old][k]));};
  auto *ep=e[now].data(),*qp=q[now].data(),*qo=q[old].data();
  for(int left=first;left<end;){
   int right=std::min(left+BATCH,end), stop=std::min(right,qlen);
   pre[0]=1;
   for(int k=left;k<right;++k){
    U z=ep[k]=E(k);
    if(!z){first_bad.store(n,std::memory_order_relaxed);z=1;}
    if(k<stop && n<nmax)pre[k-left+1]=Field::mul(pre[k-left],z);
   }
   if(stop>left && n<nmax){
    U iv=Field::pow(pre[stop-left],P-2), next=E(stop);
    for(int k=stop-1;k>=left;--k){
     U z=ep[k], zi=Field::mul(iv,pre[k-left]);
     qp[k]=Field::mul(Field::mul(qo[k+1],next),zi);
     iv=Field::mul(iv,z?z:1);next=z;
    }
   }
   left=right;
  }
  #pragma omp barrier
  // Audit only after every worker has populated the row; do not let other
  // workers overwrite it until the audit is finished.
  if(audit){
   #pragma omp master
   {
    if(!first_bad){
     for(int k=0;k<len;++k){
      U d=residue(exact(run.word,k,n)), d0=residue(exact(run.word,k+1,n-2));
      U h=residue(exact(run.word,k,n-1)), h1=residue(exact(run.word,k+1,n-1));
      if(Field::mul(ep[k],Field::mul(h,h1))!=Field::mul(d,d0))audit_error=true;
      if(k<qlen && n<nmax){
       U d1=residue(exact(run.word,k+1,n));
       if(Field::mul(qp[k],Field::mul(d,h1))!=Field::mul(d1,h))audit_error=true;
      }
     }
    }
   }
   #pragma omp barrier
  }
  if(tid==0 && n%4096==0)std::cout<<"progress trail="<<run.trail<<" n="<<n<<std::endl;
  if(int b=first_bad.load(std::memory_order_relaxed); (b && b<=n) || audit_error)break;
 }
 }
 check(!audit_error,"QD formula and exact calibration disagree");
 int bad=first_bad.load();
 for(int n=2;n<=nmax;++n){
  auto &r=report.rows[n];
  int len=L-2*(n-1);
  r={U(S),U(len-S),0};
  if(bad && n>=bad){
   if(n==bad)std::cout<<"QD fallback trail="<<run.trail<<" n="<<n<<std::endl;
   for(int k=0;k<(n==bad?len:S);++k){
    if(n==bad && e[(n&1)^1][k]!=0)continue;
    auto z=exact(run.word,k,n);
    if(n==bad)check(residue(z)==0,"zero e disagrees with exact determinant");
    log<<run.trail<<'\t'<<n<<'\t'<<k<<'\t'<<(k<S)<<'\t'<<z<<std::endl;
    if(n==bad && k<S)++r.zeros;
    check(k>=S || z!=0,"integer zero determinant found");
   }
   if(n>bad)r.aux=0;
  }
  report.last_completed=n;
 }
 return report;
}
int main(int argc,char** argv) try{
 check(argc==4 || argc==5,"usage: qd N threads output_dir [audit]");
 const int N=std::stoi(argv[1]), threads=std::stoi(argv[2]);
 check(N>=1 && N<=131072 && threads>0,"bad parameters");
 int depth=0, b=1; while(b<2*N-1){b*=2;++depth;}
 check(argc==4 || std::string(argv[4])=="audit" || std::string(argv[4])=="zero-test","bad audit mode");
 calibrate();
 auto runs=windows(b,depth);
 std::string base=argv[3]; std::ofstream log(base+"/exceptions.tsv");
 log<<"trail\tn\toffset\ttarget\texact_H\n";
 if(argc==5 && std::string(argv[4])=="zero-test"){
  try { verify({"constant",std::vector<int>(16,1),8},4,threads,false,log); }
  catch(const std::exception& e){check(std::string(e.what())=="integer zero determinant found","wrong zero-test failure");std::cout<<"zero-test: exact integer zero correctly rejected\n";return 0;}
  throw std::runtime_error("failed to reject synthetic zero");
 }
 std::cout<<"p="<<P<<" n="<<N<<" block="<<b<<" depth="<<depth<<" threads="<<threads<<std::endl;
 std::vector<Counts> rows(N+1);
 for(const auto& r:runs){
  std::cout<<"start trail="<<r.trail<<" candidate_starts="<<r.targets<<std::endl;
  auto out=verify(r,N,threads,argc==5,log);
  for(int n=1;n<=N;++n){rows[n].target+=out.rows[n].target;rows[n].aux+=out.rows[n].aux;rows[n].zeros+=out.rows[n].zeros;}
  std::cout<<"completed trail="<<r.trail<<" n="<<out.last_completed<<std::endl;
 }
 std::ofstream tab(base+"/qd_counts.tsv"); tab<<"n\tcandidates\tauxiliary\tzero_mod\n";
 U ct=0, aux=0, zs=0;
 for(int n=1;n<=N;++n){auto r=rows[n];tab<<n<<'\t'<<r.target<<'\t'<<r.aux<<'\t'<<r.zeros<<'\n';ct+=r.target;aux+=r.aux;zs+=r.zeros;}
 tab.close(); log.close();check(bool(tab)&&bool(log),"output write failed");
 std::cout<<"candidates="<<ct<<" auxiliary="<<aux<<" first_pivot_target_zeros="<<zs<<" zero_exact=0 certified_N="<<N<<'\n';
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
