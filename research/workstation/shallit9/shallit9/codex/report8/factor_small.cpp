#include <gmpxx.h>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using Z=mpz_class;
using U=uint64_t;
U mul(U a,U b,U n){ return (__uint128_t(a)*b)%n; }
U pw(U a,U d,U n){ U x=1; for(;d;d>>=1,a=mul(a,a,n)) if(d&1) x=mul(x,a,n); return x; }
bool prime64(U n) {
  if(n<2) return false;
  if(!(n&1)) return n==2;
  U d=n-1; int s=0; while(!(d&1)){d>>=1;++s;}
  // Use the first twelve prime bases; their least simultaneous strong pseudoprime is > 2^64.
  for(U a:{2,3,5,7,11,13,17,19,23,29,31,37}) {
    if(a%n==0) continue;
    U v=pw(a%n,d,n); if(v==1 || v==n-1) continue;
    int r=1; for(;r<s;++r){v=mul(v,v,n);if(v==n-1)break;}
    if(r==s) return false;
  }
  return true;
}
void solve(Z n, bool try_split, std::ostream& out) {
  if(n==1) return;
  if(mpz_sizeinbase(n.get_mpz_t(),2)<=64 && prime64(n.get_ui())){out<<" P:"<<n; return;}
  if(int p=mpz_probab_prime_p(n.get_mpz_t(),32)) {out<<(p==2?" P:":" PRP:")<<n; return;}
  if(mpz_perfect_square_p(n.get_mpz_t())) {
    Z q; mpz_sqrt(q.get_mpz_t(),n.get_mpz_t()); solve(q,try_split,out);solve(q,try_split,out); return;
  }
  if(try_split) {
    // A fixed-base stage-1 p-1 attempt. Keep the budget modest on large inputs.
    Z d, a=2;
    const unsigned bound=mpz_sizeinbase(n.get_mpz_t(),2)<384 ? 256 : 0;
    for(unsigned p=2;p<=bound;++p) if(prime64(p)) {
      unsigned e=p; while(e<=bound/p) e*=p;
      mpz_powm_ui(a.get_mpz_t(),a.get_mpz_t(),e,n.get_mpz_t());
    }
    if(bound) {a-=1; mpz_gcd(d.get_mpz_t(),a.get_mpz_t(),n.get_mpz_t());if(d!=1 && d!=n){solve(d,false,out);solve(n/d,false,out);return;}}
  }
  out<<" C:"<<n;
}
int main() {
  Z n;
  while(std::cin>>n) {
    if(n<2) return 1;
    solve(n,true,std::cout); std::cout<<'\n';
  }
}
