// Independent census on q=128k+1; different sieve domain from generator/Python replay.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using i64=int64_t;
i64 inverse(i64 a,i64 p){i64 b=p,u=1,v=0;while(b){i64 t=a/b;auto c=a-t*b;a=b;b=c;c=u-t*v;u=v;v=c;}if(a!=1)throw std::runtime_error("inverse");u%=p;return u<0?u+p:u;}
int main(int argc,char**argv){
 if(argc!=2&&argc!=4)throw std::runtime_error("census OUTPUT [LO HI]");
 i64 lo=argc==4?std::stoll(argv[2]):1000000000LL,hi=argc==4?std::stoll(argv[3]):44003367762LL;
 i64 bound=std::sqrt((long double)(hi-1));while((bound+1)*(bound+1)<hi)++bound;
 std::vector<bool> b(bound+1,false);std::vector<i64> primes,rs;
 for(i64 p=2;p<=bound;p++)if(!b[p]){if(p!=2){primes.push_back(p);rs.push_back((p-inverse(128,p))%p);}if(p*p<=bound)for(i64 j=p*p;j<=bound;j+=p)b[j]=true;}
 const bool count_only=std::string(argv[1])=="-";std::ofstream out;if(!count_only)out.open(argv[1]);i64 count=0; i64 first=(lo-1+127)/128,last=(hi-2)/128;
 for(i64 a=first;a<=last;a+=500000){i64 n=std::min<i64>(500000,last-a+1);std::vector<bool> comp(n,false);
  for(size_t j=0;j<primes.size();j++){i64 p=primes[j],offset=(rs[j]-a%p+p)%p;for(i64 k=offset;k<n;k+=p)comp[k]=true;}
  for(i64 k=0;k<n;k++)if(!comp[k]){++count;if(!count_only)out<<128*(a+k)+1<<'\n';}
 }
 if(!count_only&&!out)throw std::runtime_error("census output failed");std::cout<<count<<"\n";
}
