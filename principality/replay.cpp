// Independent compact-certificate arithmetic replay, using PARI only.
// It does not include the optimized search engine or FLINT basis/norm code.
#include <pari/pari.h>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <iostream>
#include <ctime>
GEN integer(const std::string&s){return s[0]=='-'?negi(strtoi(s.c_str()+1)):strtoi(s.c_str());}
int main(int argc,char**argv){
 if(argc!=3){std::cerr<<"usage: standalone_replay CERTIFICATES.txt RECEIPT.json\n";return 2;}
 pari_init(64000000,65536);
 GEN x=pol_x(0);std::vector<GEN>b(129),c(128);b[0]=stoi(2);b[1]=x;
 for(int j=2;j<=128;j++)b[j]=gsub(gmul(x,b[j-1]),b[j-2]);
 GEN minimal=b[128];b[0]=pol_1(0);c[0]=pol_1(0);
 for(int j=1;j<128;j++)c[j]=gadd(c[j-1],b[j]);
 pari_sp stable=avma;std::ifstream input(argv[1]);if(!input)return 3;
 std::string line;unsigned norms=0,primes=0;
 while(std::getline(input,line)){
  if(line.empty())continue;std::istringstream in(line);std::string basis,ns;int terms,nfac;
  in>>basis>>ns>>terms>>nfac;if(terms<1||terms>128||(basis!="b"&&basis!="c"))return 4;
  GEN element=gen_0;
  for(int k=0;k<terms;k++){
   int j;std::string coefficient;in>>j>>coefficient;if(j<0||j>127)return 5;
   element=gadd(element,gmul(integer(coefficient),basis=="c"?c[j]:b[j]));
  }
  GEN actual=gabs(ZX_resultant(minimal,element),DEFAULTPREC);
  GEN expected=strtoi(ns.c_str());if(!gequal(actual,expected)){std::cerr<<"PARI norm mismatch at record "<<norms<<" expected "<<ns<<" actual "<<GENtostr(actual)<<"\n";return 6;}
  GEN product=gen_1;
  for(int k=0;k<nfac;k++){
   std::string ps;unsigned exponent;in>>ps>>exponent;GEN p=strtoi(ps.c_str());
   if(!exponent||!isprime(p)){std::cerr<<"factor primality failure\n";return 7;}
   product=mulii(product,powiu(p,exponent));primes++;
  }
  if(!gequal(product,actual)){std::cerr<<"factor reconstruction failure\n";return 8;}
  norms++;avma=stable;
 }
 std::ofstream out(argv[2]);out<<"{\"status\":\"PASS\",\"implementation\":\"PARI-only independent polynomial construction and integer resultant\",\"norm_checks\":"<<norms<<",\"proved_factor_checks\":"<<primes<<",\"cpu_seconds\":"<<double(clock())/CLOCKS_PER_SEC<<"}\n";
}
