// Count distinct substrings by the length intervals of a suffix automaton.
// Independent of the QD program's two-trail packing and REPORT6's sorted suffixes.
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
struct State { int link=-1,len=0; std::array<int,4> next{}; };
std::string substitute(const std::string& w){
 const std::array<std::string,4> morph={"12","23","14","32"};
 std::string v; v.reserve(2*w.size()); for(char c:w)v+=morph[c-'1']; return v;
}
std::set<std::string> pairs(const std::string& w){
 std::set<std::string> out; for(size_t i=1;i<w.size();++i)out.insert(w.substr(i-1,2)); return out;
}
int main(int argc,char**argv) try {
 if(argc!=2)throw std::runtime_error("usage: factors max_order");
 const int N=std::stoi(argv[1]); if(N<1||N>131072)throw std::runtime_error("bad max_order");
 std::string p="12";
 while(true){auto z=substitute(p); if(pairs(p)==pairs(z))break; p=std::move(z);}
 auto covered=pairs(p); size_t last=0;
 for(auto& u:covered)last=std::max(last,p.find(u));
 std::string w=p.substr(0,last+2);
 for(int b=1;b<2*N-1;b*=2)w=substitute(w);
 std::vector<State> sam; sam.reserve(2*w.size()); sam.emplace_back();
 int tail=0;
 for(char c:w){
  int a=c-'1', x=tail, y=int(sam.size()); sam.emplace_back();
  sam[y].len=sam[x].len+1; tail=y;
  for(;x>=0 && !sam[x].next[a];x=sam[x].link)sam[x].next[a]=y;
  if(x<0){sam[y].link=0;continue;}
  int t=sam[x].next[a];
  if(sam[x].len+1==sam[t].len){sam[y].link=t;continue;}
  int clone=int(sam.size()); State copy=sam[t]; sam.push_back(copy);
  sam[clone].len=sam[x].len+1;
  for(;x>=0 && sam[x].next[a]==t;x=sam[x].link)sam[x].next[a]=clone;
  sam[y].link=sam[t].link=clone;
 }
 std::vector<int64_t> diff(2*N+1);
 for(size_t i=1;i<sam.size();++i){
  int lo=sam[sam[i].link].len+1, hi=std::min(sam[i].len,2*N-1);
  if(lo<=hi){++diff[lo];--diff[hi+1];}
 }
 std::cerr<<"actual_prefix="<<w.size()<<" pair_language="<<covered.size()<<" states="<<sam.size()<<'\n';
 std::cout<<"length\tfactors\n";
 int64_t count=0;for(int l=1;l<2*N;++l)std::cout<<l<<'\t'<<(count+=diff[l])<<'\n';
 if(!std::cout)throw std::runtime_error("write failed");
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
