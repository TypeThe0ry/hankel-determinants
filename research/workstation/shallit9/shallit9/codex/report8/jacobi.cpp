#include <gmpxx.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using Z=mpz_class;
using Q=mpq_class;
using V=std::vector<Z>;
const int sigma[5][2]={{0,0},{1,2},{2,3},{1,4},{3,2}};
void check(bool yes, const char *what) { if(!yes) throw std::runtime_error(what); }
Z divexact(const Z& a, const Z& b) {
  check(b!=0 && mpz_divisible_p(a.get_mpz_t(),b.get_mpz_t()),"non-exact integer division");
  Z r; mpz_divexact(r.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t()); return r;
}
Q ratio(const Z& a, const Z& b) {check(b!=0,"zero denominator"); Q r(a,b); r.canonicalize(); return r;}
int binletter(int i) {
  int a=1;
  for(int mask=1<<30;mask;mask>>=1) a=sigma[a][bool(i&mask)];
  return a;
}
std::vector<int> letters(int length) {
  std::vector<int> a={1};
  while(int(a.size())<length) {
    std::vector<int> b;
    for(int x:a) {b.push_back(sigma[x][0]); b.push_back(sigma[x][1]);}
    a.swap(b);
  }
  a.resize(length);
  for(int i=0;i<length;++i) check(a[i]==binletter(i),"moment generators disagree");
  return a;
}
std::vector<V> wall(const std::vector<int>& a, int n) {
  std::vector<V> w={{}};
  w[0].assign(a.size()+1,1);
  w.emplace_back(a.begin(),a.end());
  for(int i=2;i<=n;++i) {
    const V &p=w[i-1],&q=w[i-2];
    V r(p.size()-2);
    for(size_t k=0;k<r.size();++k) {
      r[k]=divexact(p[k]*p[k+2]-p[k+1]*p[k+1],q[k+2]);
      check(r[k]!=0,"zero Hankel pivot");
    }
    w.push_back(std::move(r));
  }
  return w;
}
Z pair(const V& poly, int k) {
  Z t=0;
  for(size_t i=0;i<poly.size();++i)
    mpz_addmul_ui(t.get_mpz_t(),poly[i].get_mpz_t(),binletter(k+i));
  return t;
}
unsigned long v2(const Z& z) { check(z!=0,"valuation of zero"); return mpz_scan1(z.get_mpz_t(),0); }
void fields(std::ostream& out,const Q& v) {
  const Z n=v.get_num(),d=v.get_den();
  out<<'\t'<<n<<'\t'<<d<<'\t'<<mpz_sgn(n.get_mpz_t())<<'\t';
  if(n!=0) out<<v2(n); else out<<"NA";
  out<<'\t'<<v2(d);
}
int main(int argc,char** argv) try {
  check(argc==4,"usage: jacobi MAX_J MAX_K OUTDIR");
  int J=std::stoi(argv[1]),K=std::stoi(argv[2]); std::string dir=argv[3];
  check(J>=1 && J<=512 && K>=0 && K<=8,"parameter outside supported range");
  const auto a=letters(K+2*J+2);
  const auto w=wall(a,J+1);
  std::ofstream out(dir+"/coefficients_k0-"+std::to_string(K)+".tsv"), hp(dir+"/hankel_k0-"+std::to_string(K)+".tsv");
  out.exceptions(std::ios::badbit|std::ios::failbit); hp.exceptions(std::ios::badbit|std::ios::failbit);
  out<<"k\tj\tb_num\tb_den\tb_sign\tb_num_v2\tb_den_v2\tc_num\tc_den\tc_sign\tc_num_v2\tc_den_v2\n";
  hp<<"k\tn\tH\tH_shift1\n";
  uint64_t orth=0;
  for(int k=0;k<=K;++k) {
    V prev={},cur={1}; Z hprev=1, hcur=1; Q h_j(a[k]), det(1), c(0);
    hp<<k<<"\t0\t1\t1\n";
    for(int j=0;j<=J;++j) {
      // Independent fraction-free recurrence for q_j=H_j*P_j.
      // No values from the condensed wall feed this recurrence.
      Z hnext=pair(cur,k+j),t=pair(cur,k+j+1),u=j?cur[j-1]:Z(0);
      for(int r=0;r<j;++r) {check(pair(cur,k+r)==0,"failed exact orthogonality"); ++orth;}
      Q b2=ratio(t,hnext)+ratio(u,hcur);
      const Z &D=w[j][k],&S=w[j][k+1],&E=w[j+1][k],&T=w[j+1][k+1];
      Q odd=ratio(T*D,E*S),even(0);
      if(j) even=ratio(E*w[j-1][k+1],D*S);
      Q b=even+odd;
      check(b==b2 && hnext==E && hcur==D,"independent b or determinant disagrees");
      if(j) {
        c=ratio(w[j-1][k]*E,D*D);
        Q c2=ratio(hprev*hnext,hcur*hcur);
        Q oddprev=ratio(S*w[j-1][k],D*w[j-1][k+1]);
        check(c!=0 && c==c2 && c==oddprev*even,"independent c or contraction disagrees");
        h_j *= c;
      }
      det*=h_j;
      check(det==Q(E),"Hankel product disagrees");
      hp<<k<<'\t'<<j+1<<'\t'<<E<<'\t'<<T<<'\n';
      out<<k<<'\t'<<j; fields(out,b);
      if(j) fields(out,c); else out<<"\tNA\tNA\tNA\tNA\tNA";
      out<<'\n';
      if(j==J) break;
      V next(j+2); Z denom=hcur*hcur, s=hcur*hnext, v=t*hcur+u*hnext, wprev=hnext*hnext;
      for(int i=0;i<=j+1;++i) {
        Z numer=0;
        if(i>0) numer+=s*cur[i-1];
        if(i<=j) numer-=v*cur[i];
        if(i<j) numer-=wprev*prev[i];
        next[i]=divexact(numer,denom);
      }
      prev=std::move(cur); cur=std::move(next); hprev=hcur; hcur=hnext;
    }
    std::cout << "k="<<k<<" b="<<J+1<<" c="<<J<<" nonzero_c="<<J<<" products="<<J+1<<" exact_crosscheck=PASS\n";
  }
  out.close(); hp.close();
  std::cout<<"moments="<<a.size()<<" orthogonality_checks="<<orth<<"\n";
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
