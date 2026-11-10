#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <numeric>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>
using u64=uint64_t; using u128=__uint128_t;
u64 mul(u64 a,u64 b,u64 m){return (u128)a*b%m;}
u64 pw(u64 a,u64 b,u64 m){u64 z=1;for(;b;b>>=1,a=mul(a,a,m))if(b&1)z=mul(z,a,m);return z;}
const u64 bases[]={2,325,9375,28178,450775,9780504,1795265022};
bool prime(u64 n){if(n<2)return false;for(u64 p:{2,3,5,7,11,13,17,19,23,29,31,37}){if(n%p==0)return n==p;}u64 d=n-1,s=0;while(!(d&1))d>>=1,++s;for(u64 a:bases){if(a%n==0)continue;u64 x=pw(a%n,d,n);if(x==1||x==n-1)continue;bool ok=false;for(u64 j=1;j<s;j++){x=mul(x,x,n);if(x==n-1){ok=true;break;}}if(!ok)return false;}return true;}
struct E {u64 a,b;};
u64 Q,D;
std::ofstream records;
E em(E x,E y){return {(mul(x.a,y.a,Q)+mul(D,mul(x.b,y.b,Q),Q))%Q,(mul(x.a,y.b,Q)+mul(x.b,y.a,Q))%Q};}
E ep(E x,u64 k){E r{1,0};for(;k;k>>=1,x=em(x,x))if(k&1)r=em(r,x);return r;}
bool eq(E x,E y){return x.a==y.a&&x.b==y.b;}
std::vector<int> reps(u64 q){std::set<int> used;std::vector<int> r;for(int j=1;j<128;j+=2)if(!used.count(j)){r.push_back(j);int x=j;do{used.insert(x);x=(x*(q%128))%128;}while(x!=j);}return r;}
int val(u64 x){return __builtin_ctzll(x);}
u64 nextAP(u64 target,u64 modulus,u64 residue,bool reverse=false){u64 x;if(reverse)x=target-((target+modulus-residue)%modulus);else x=target+((residue+modulus-target%modulus)%modulus);while(!prime(x)){if(reverse)x-=modulus;else x+=modulus;}return x;}
std::vector<u64> sample(){std::set<u64> out;const u64 L=1000000000,H2=1696078537,H1=1700000000;for(u64 r:{1,63,65,127}){u64 h=r==1?H1:H2;std::set<u64> t;for(int i=0;i<=20;i++)t.insert(nextAP(L+(h-L)*i/20,128,r,i==20));if(r==1||r==127){for(int v:{12,16,20,24}){u64 mod=1ULL<<v;u64 x=nextAP(L,mod,r==1?1:mod-1);if(x>h)throw std::runtime_error("high valuation unavailable");t.insert(x);}}else{for(int i:{1,3,5,7})t.insert(nextAP(L+(h-L)*i/8,128,r));}for(int k=1;t.size()<25;k++)t.insert(nextAP(L+1234567ULL*k,128,r));for(u64 q:t)out.insert(q);}return {out.begin(),out.end()};}
void run(u64 q,std::string dir,std::ofstream &metrics){auto started=std::chrono::steady_clock::now();double cpu0=(double)clock()/CLOCKS_PER_SEC;Q=q;if(q<=1000000000ULL||q>=45000000000ULL||q%128!=1)throw std::runtime_error("require 1e9 < q < 45e9 and q=1 mod128");bool two=q%128!=1;if(two&&q>1700000000ULL)throw std::runtime_error("large q extension must have degree1");D=0;E eta;
 if(!prime(q))throw std::runtime_error("q composite");
 if(two){D=2;while(pw(D,(q-1)/2,q)!=q-1)++D;for(u64 a=0;;a++){eta=ep({a,1},(q*q-1)/128);if(eq(ep(eta,64),{q-1,0}))break;}}
 else {for(u64 a=2;;a++){eta={pw(a,(q-1)/128,q),0};if(eta.a&&pw(eta.a,64,q)==q-1)break;}}
 auto rr=reps(q);std::vector<std::vector<int64_t>> co;
 for(int j:rr){std::vector<int64_t> c(128);for(int i=1;i<128;i++){E x=ep(eta,(j*i)%128);E y=two?ep(x,q):E{0,0};if((x.b+y.b)%q)throw std::runtime_error("trace not rational");c[i]=(x.a+y.a)%q;c[0]-=c[i];}co.push_back(c);}
 std::vector<bool> closed(rr.size(),false);int remain=rr.size();u64 k=0,prime_count=0;std::ostringstream w;w<<"{\"q\":"<<q<<",\"degree\":"<<(two?2:1)<<",\"D\":"<<D<<",\"eta\":["<<eta.a<<","<<eta.b<<"],\"witnesses\":[";bool comma=false;
 for(;k<20000&&remain;){++k;if((u128)512*q*k+1>UINT64_MAX)throw std::runtime_error("auxiliary overflow");u64 p=512*q*k+1;if(!prime(p))continue;++prime_count;u64 a2=2,aq=2;while(pw(a2,p-1,p)!=1 || std::gcd((pw(a2,(p-1)/2,p)+p-1)%p,p)!=1)++a2;while(pw(aq,p-1,p)!=1 || std::gcd((pw(aq,(p-1)/q,p)+p-1)%p,p)!=1)++aq;u64 z=0;for(u64 a=2;!z;a++){u64 x=pw(a,(p-1)/512,p);if(pw(x,256,p)==p-1)z=x;}
  std::vector<u64> xi(128);u64 b=1;for(int i=0;i<128;i++){u64 t=pw(z,b,p);xi[i]=(2+2*p-t-pw(t,p-2,p))%p;b=b*5%512;}
  for(size_t t=0;t<rr.size();t++)if(!closed[t]){u64 u=1;for(int i=0;i<128;i++){int64_t c=co[t][i];u64 a=xi[i];if(c<0)a=pw(a,p-2,p),c=-c;u=mul(u,pw(a,c,p),p);}u64 v=pw(u,(p-1)/q,p);if(v!=1){if(comma)w<<",";comma=true;w<<"{\"j\":"<<rr[t]<<",\"p\":"<<p<<",\"k\":"<<k<<",\"a2\":"<<a2<<",\"aq\":"<<aq<<",\"z\":"<<z<<",\"U\":"<<u<<",\"W\":"<<v<<"}";closed[t]=true;--remain;}}
 }
 w<<"],\"unresolved\":[";comma=false;for(size_t t=0;t<rr.size();t++)if(!closed[t]){if(comma)w<<",";comma=true;w<<rr[t];}w<<"]}\n";records<<w.str();
 double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count(),cpu=(double)clock()/CLOCKS_PER_SEC-cpu0;
 metrics<<"{\"q\":"<<q<<",\"residue\":"<<q%128<<",\"v_minus\":"<<val(q-1)<<",\"v_plus\":"<<val(q+1)<<",\"orbits\":"<<rr.size()<<",\"unresolved\":"<<remain<<",\"auxiliary_integer_attempts\":"<<k<<",\"auxiliary_primes\":"<<prime_count<<",\"wall_seconds\":"<<wall<<",\"cpu_seconds\":"<<cpu<<"}\n";metrics.flush();std::cout<<q<<" "<<remain<<" "<<cpu<<std::endl;
}

std::vector<u64> sieve(u64 lo,u64 hi){
 std::vector<bool> b(hi-lo,true);if(lo==0)b[0]=false;if(lo<=1&&hi>1)b[1-lo]=false;
 u64 limit=(u64)std::sqrt((long double)(hi-1));while((limit+1)*(limit+1)<hi)++limit;
 std::vector<bool> small(limit+1,true);small[0]=small[1]=false;
 for(u64 a=2;a*a<=limit;++a)if(small[a])for(u64 z=a*a;z<=limit;z+=a)small[z]=false;
 for(u64 a=2;a<=limit;++a)if(small[a])for(u64 z=std::max(a*a,((lo+a-1)/a)*a);z<hi;z+=a)b[z-lo]=false;
 std::vector<u64> qs;for(u64 q=lo;q<hi;++q)if(b[q-lo]&&q>1000000000ULL){u64 r=q%128;if(r==1&&q<45000000000ULL)qs.push_back(q);}return qs;
}
int main(int argc,char**argv){try{
 if(argc!=4)throw std::runtime_error("usage: generate OUTPUT_DIRECTORY LO HI | generate OUTPUT_DIRECTORY single Q");
 std::string out=argv[1];std::vector<u64> qs;
 if(std::string(argv[2])=="single"){qs.push_back(std::stoull(argv[3]));}
 else if(std::string(argv[2])=="controls"){qs=sample();for(u64 q:{191ULL,193ULL,257ULL,383ULL,65537ULL})qs.push_back(q);std::sort(qs.begin(),qs.end());}
 else qs=sieve(std::stoull(argv[2]),std::stoull(argv[3]));
 records.open(out+"/records.jsonl");std::ofstream m(out+"/metrics.jsonl");for(u64 q:qs)run(q,out,m);
 if(!records||!m)throw std::runtime_error("output stream failed");
}catch(std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
