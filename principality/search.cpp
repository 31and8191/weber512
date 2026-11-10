#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/ulong_extras.h>
#ifdef ulong
#undef ulong
#endif
#include <pari/pari.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using U=uint64_t;using UU=__uint128_t;
struct Z{
 fmpz_t v;Z(){fmpz_init(v);}Z(const std::string&s){fmpz_init(v);fmpz_set_str(v,s.c_str(),10);}
 Z(const Z&o){fmpz_init_set(v,o.v);}Z&operator=(const Z&o){fmpz_set(v,o.v);return *this;}~Z(){fmpz_clear(v);}
 std::string str()const{char*s=fmpz_get_str(nullptr,10,v);std::string a(s);flint_free(s);return a;}
};
double cpu(){return double(clock())/CLOCKS_PER_SEC;}
struct Field{
 fmpz_poly_t b[129],c[128];double emb[2][128][128];
 Field(){
  for(auto&x:b)fmpz_poly_init(x);for(auto&x:c)fmpz_poly_init(x);
  fmpz_poly_set_si(b[0],2);fmpz_poly_set_coeff_si(b[1],1,1);
  for(int k=2;k<=128;k++){fmpz_poly_shift_left(b[k],b[k-1],1);fmpz_poly_sub(b[k],b[k],b[k-2]);}
  fmpz_poly_set_si(b[0],1);fmpz_poly_set(c[0],b[0]);for(int k=1;k<128;k++)fmpz_poly_add(c[k],c[k-1],b[k]);
  const double pi=acos(-1.);
  for(int a=0;a<128;a++){double cumulative=0;for(int k=0;k<128;k++){
   double v=k?2*cos(2*pi*(2*a+1)*k/512):1;cumulative+=v;emb[0][k][a]=v;emb[1][k][a]=cumulative;
  }}
 }
 void polynomial(fmpz_poly_t p,int basis,const int*ix,const int*sg,int n){
  fmpz_poly_zero(p);fmpz_poly_t t;fmpz_poly_init(t);
  for(int j=0;j<n;j++){fmpz_poly_scalar_mul_si(t,basis?c[ix[j]]:b[ix[j]],sg[j]);fmpz_poly_add(p,p,t);}fmpz_poly_clear(t);
 }
 // Successive relative norms along alpha -> alpha^2-2, reducing at each level.
 void norm(fmpz_t result,const fmpz_poly_t input){
  fmpz_poly_t p,a,d,t,v;for(auto x:{p,a,d,t,v})fmpz_poly_init(x);fmpz_poly_set(p,input);Z coeff,two("2");
  for(int degree=128;degree>=2;degree/=2){
   fmpz_poly_zero(a);fmpz_poly_zero(d);
   for(int j=0;j<=fmpz_poly_degree(p);j++){fmpz_poly_get_coeff_fmpz(coeff.v,p,j);fmpz_poly_set_coeff_fmpz((j&1)?d:a,j/2,coeff.v);}
   fmpz_poly_taylor_shift(a,a,two.v);fmpz_poly_taylor_shift(d,d,two.v);fmpz_poly_mul(a,a,a);fmpz_poly_mul(d,d,d);
   fmpz_poly_shift_left(t,d,1);fmpz_poly_scalar_mul_ui(v,d,2);fmpz_poly_add(t,t,v);fmpz_poly_sub(a,a,t);fmpz_poly_rem(p,a,b[degree/2]);
  }
  fmpz_poly_get_coeff_fmpz(result,p,0);fmpz_abs(result,result);for(auto x:{p,a,d,t,v})fmpz_poly_clear(x);
 }
 long double approximate(int basis,const int*ix,const int*sg,int n){
  long double product=1;
  for(int a=0;a<128;a++){double v=0;for(int k=0;k<n;k++)v+=sg[k]*emb[basis][ix[k]][a];if(fabs(v)<1e-12)return 0;product*=fabs(v);}
  return product;
 }
};
U mul(U a,U b,U p){return UU(a)*b%p;}
U power(U a,UU e,U p){U r=1;for(;e;e>>=1,a=mul(a,a,p))if(e&1)r=mul(r,a,p);return r;}
struct Quad{U a,b;};
Quad qm(Quad a,Quad b,U d,U p){return {(mul(a.a,b.a,p)+mul(d,mul(a.b,b.b,p),p))%p,(mul(a.a,b.b,p)+mul(a.b,b.a,p))%p};}
Quad qp(Quad a,UU e,U d,U p){Quad r{1,0};for(;e;e>>=1,a=qm(a,a,d,p))if(e&1)r=qm(r,a,d,p);return r;}
U root(U p,std::mt19937_64&rng){
 if(p%512==1){for(;;){U a=2+rng()%(p-3);U t=power(a,(p-1)/512,p);if(power(t,256,p)==p-1)return(t+power(t,p-2,p))%p;}}
 if(p%512!=511)throw std::runtime_error("target not split");
 U d=2;while(power(d,(p-1)/2,p)!=p-1)d++;
 for(;;){Quad a{rng()%p,1+rng()%(p-1)};Quad t=qp(a,(UU(p)*p-1)/512,d,p);Quad test=qp(t,256,d,p);
  if(test.a==p-1&&test.b==0){Quad frob=qm(t,{t.a,(p-t.b)%p},d,p);if(frob.a!=1||frob.b!=0)throw std::runtime_error("root norm");return(2*t.a)%p;}
 }
}
std::vector<U> residues(U p,U alpha,int basis){
 std::vector<U> r(128);r[0]=1;U previous=2,current=alpha,cumulative=1;
 for(int j=1;j<=128;j++){U value=current;cumulative=(cumulative+value)%p;if(j<128)r[j]=basis?cumulative:value;
  U next=(mul(alpha,current,p)+p-previous)%p;previous=current;current=next;
  if(j==128&&value!=0)throw std::runtime_error("not a C128 root");
 }return r;
}
struct Knowledge{
 std::vector<Z> primes;std::unordered_set<std::string> known;Z product;
 Knowledge(const std::string&path){fmpz_one(product.v);add("2");for(U q=3;q<65536;q+=2)if(q%512!=1&&q%512!=511&&n_is_prime(q))add(std::to_string(q));
  std::ifstream in(path);std::string s;while(in>>s)add(s);
 }
 bool add(const std::string&s){if(!known.insert(s).second)return false;primes.emplace_back(s);fmpz_mul(product.v,product.v,primes.back().v);return true;}
 void strip(fmpz_t result,const fmpz_t n){fmpz_set(result,n);Z g;for(;;){fmpz_gcd(g.v,result,product.v);if(fmpz_is_one(g.v))break;fmpz_divexact(result,result,g.v);}}
 std::vector<std::pair<std::string,int>> factor(const fmpz_t n,const std::vector<std::string>&unknown){
  Z rest;fmpz_set(rest.v,n);std::vector<std::pair<std::string,int>> out;
  auto take=[&](const Z&p,const std::string&s){int e=0;while(fmpz_divisible(rest.v,p.v)){fmpz_divexact(rest.v,rest.v,p.v);e++;}if(e)out.push_back({s,e});};
  for(const auto&s:unknown){Z p(s);take(p,s);}for(const auto&p:primes){if(fmpz_is_one(rest.v))break;if(fmpz_divisible(rest.v,p.v))take(p,p.str());}
  if(!fmpz_is_one(rest.v))throw std::runtime_error("incomplete retained factorization");
  std::sort(out.begin(),out.end(),[](auto&a,auto&b){return a.first.size()!=b.first.size()?a.first.size()<b.first.size():a.first<b.first;});return out;
 }
};
struct Slot{U key;uint32_t code;uint32_t pad;};
// Norms of odd nonsplit prime ideals have even residue degree. After removing
// the target and all known factors, an all-nonsplit square cofactor is harmless.
// Classify its complete word-size square-root factorization, rather than assuming
// every square is principal (split-prime squares are expressly rejected).
bool strip_nonsplit_square(Knowledge&knowledge,fmpz_t rest){
 if(fmpz_cmp_ui(rest,1)<=0||!fmpz_is_square(rest))return false;
 Z square_root;fmpz_sqrt(square_root.v,rest);if(!fmpz_abs_fits_ui(square_root.v))return false;
 U value=fmpz_get_ui(square_root.v);n_factor_t factors;n_factor_init(&factors);n_factor(&factors,value,1);
 for(int j=0;j<factors.num;j++){U p=factors.p[j];if(p%512==1||p%512==511)return false;}
 for(int j=0;j<factors.num;j++)knowledge.add(std::to_string(factors.p[j]));
 fmpz_one(rest);return true;
}
U mix(U x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
uint32_t encode(int*ix,int*sg){uint32_t c=0;for(int k=0;k<3;k++){c|=uint32_t(ix[k])<<(7*k);if(sg[k]<0)c|=1U<<(21+k);}return c+1;}
void decode(uint32_t c,int*ix,int*sg){c--;for(int k=0;k<3;k++){ix[k]=(c>>(7*k))&127;sg[k]=(c&(1U<<(21+k)))?-1:1;}}
U sum_res(const std::vector<U>&r,const int*ix,const int*sg,int n,U p){int64_t s=0;for(int k=0;k<n;k++)s+=sg[k]*int64_t(r[ix[k]]);s%=int64_t(p);if(s<0)s+=p;return s;}
void sample_terms(std::mt19937_64&rng,int*ix,int*sg,int n,bool constant=false,bool twos=false){
 bool used[128]={};int start=0;if(constant){ix[0]=0;sg[0]=1;used[0]=true;start=1;}
 for(int k=start;k<n;k++){do{ix[k]=rng()%128;}while(used[ix[k]]);used[ix[k]]=true;sg[k]=(rng()&1)?1:-1;if(twos&&(rng()%8==0))sg[k]*=2;}
}
struct Stats{U trials=0,modular_hits=0,screen_pass=0,norms=0,records=0,newfacts=0,edges=0;double normcpu=0,stripcpu=0;};
void search(int argc,char**argv){
 // engine search MODE BASIS TERMS SEED CPU_SECONDS SOFT_WALL TARGET MAX_NORM KNOWN OUT
 if(argc!=13)throw std::runtime_error("search arguments");
 std::string mode=argv[2];int basis=std::string(argv[3])=="c",terms=atoi(argv[4]);U seed=strtoull(argv[5],0,10),target=strtoull(argv[8],0,10);
 double cpulimit=atof(argv[6]),walllimit=atof(argv[7]);long double maxnorm=strtold(argv[9],0);std::string knownfile=argv[10],prefix=argv[11];
 // argv12 is a human-readable immutable job identifier used in retained records.
 std::string label=argv[12];Field field;Knowledge knowledge(knownfile);std::mt19937_64 rng(seed);Stats st;
 std::ofstream records(prefix+".jsonl");auto began=std::chrono::steady_clock::now();double start=cpu(),last=0;
 auto wall=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count();};
 std::vector<Slot> table;std::vector<U> rs;U salt=rng();const U mask=(1U<<21)-1;double root_epoch=0;U root_refreshes=0;
 auto refresh_root=[&](){U alpha=root(target,rng);rs=residues(target,alpha,basis);table.assign(mask+1,Slot{});salt=rng();
  int ix[3],sg[3];for(U i=0;i<1000000;i++){sample_terms(rng,ix,sg,3);U s=sum_res(rs,ix,sg,3,target);table[mix(s^salt)&mask]={s,encode(ix,sg),0};}
  root_epoch=cpu()-start;root_refreshes++;
 };
 if(target){if(!n_is_prime(target))throw std::runtime_error("composite target");refresh_root();}
 auto checkpoint=[&](bool complete){records.flush();std::ofstream f(prefix+".stats.json");f<<"{\"label\":\""<<label<<"\",\"basis\":\""<<(basis?"c":"b")<<"\",\"mode\":\""<<mode<<"\",\"terms\":"<<terms<<",\"target\":"<<target<<",\"seed\":"<<seed<<",\"cpu_seconds\":"<<cpu()-start<<",\"wall_seconds\":"<<wall()<<",\"trials\":"<<st.trials<<",\"modular_hits\":"<<st.modular_hits<<",\"screen_pass\":"<<st.screen_pass<<",\"norms\":"<<st.norms<<",\"records\":"<<st.records<<",\"newfacts\":"<<st.newfacts<<",\"edges\":"<<st.edges<<",\"norm_cpu\":"<<st.normcpu<<",\"strip_cpu\":"<<st.stripcpu<<",\"complete\":"<<(complete?"true":"false")<<"}\n";};
 std::unordered_set<std::string> seen_norms,edge_partners;fmpz_poly_t poly;fmpz_poly_init(poly);Z norm,rest,work,pz(std::to_string(target));
 bool foundtarget=false;U supportlimit=100000000000000ULL;
 auto emit=[&](int*ix,int*sg,const std::vector<std::string>&unknown,const std::string&kind){
  auto facts=knowledge.factor(norm.v,unknown);records<<"{\"basis\":\""<<(basis?"c":"b")<<"\",\"coeff\":[";
  for(int k=0;k<terms;k++){if(k)records<<",";records<<"["<<ix[k]<<","<<sg[k]<<"]";}
  records<<"],\"norm\":\""<<norm.str()<<"\",\"factors\":[";
  for(size_t k=0;k<facts.size();k++){if(k)records<<",";records<<"[\""<<facts[k].first<<"\","<<facts[k].second<<"]";}
  records<<"],\"kind\":\""<<kind<<"\",\"target\":"<<target<<",\"job\":\""<<label<<"\",\"cpu\":"<<cpu()-start<<"}\n";st.records++;
 };
 while(true){
  if((st.trials&1023)==0){if(cpu()-start>=cpulimit||wall()>=walllimit||st.records>=1200)break;if(cpu()-start-last>3){checkpoint(false);last=cpu()-start;}if(target&&cpu()-start-root_epoch>2)refresh_root();if(seen_norms.size()>20000)seen_norms.clear();}
  st.trials++;int ix[12],sg[12];
  if(target){
   sample_terms(rng,ix,sg,terms-3);U sum=sum_res(rs,ix,sg,terms-3,target);U key=sum?target-sum:0;Slot v=table[mix(key^salt)&mask];
   if((st.trials&15)==0){U s=sum_res(rs,ix,sg,3,target);table[mix(s^salt)&mask]={s,encode(ix,sg),0};}
   if(!v.code||v.key!=key)continue;decode(v.code,ix+terms-3,sg+terms-3);bool distinct=true;
   for(int a=0;a<terms;a++)for(int b=0;b<a;b++)if(ix[a]==ix[b])distinct=false;if(!distinct)continue;st.modular_hits++;
  }else sample_terms(rng,ix,sg,terms,(rng()&1),mode=="random2");
  long double approximate=field.approximate(basis,ix,sg,terms);if(approximate<.5L||approximate>maxnorm)continue;st.screen_pass++;
  field.polynomial(poly,basis,ix,sg,terms);double tick=cpu();field.norm(norm.v,poly);st.normcpu+=cpu()-tick;st.norms++;
  if(fmpz_cmp_ui(norm.v,1)<=0)continue;if(target&&!fmpz_divisible(norm.v,pz.v))throw std::runtime_error("target norm divisibility failed");
  if(!seen_norms.insert(norm.str()).second)continue;
  if(target){fmpz_divexact(work.v,norm.v,pz.v);if(fmpz_divisible(work.v,pz.v))continue;}else fmpz_set(work.v,norm.v);
  tick=cpu();knowledge.strip(rest.v,work.v);st.stripcpu+=cpu()-tick;
  bool nonsplit_square=target&&strip_nonsplit_square(knowledge,rest.v);
  if(fmpz_is_one(rest.v)){
   if(target){emit(ix,sg,{std::to_string(target)},nonsplit_square?"one_unknown_nonsplit_square":"one_unknown");st.newfacts++;foundtarget=true;break;}continue;
  }
  if(!fmpz_abs_fits_ui(rest.v))continue;U q=fmpz_get_ui(rest.v);if(q>supportlimit||(q%512!=1&&q%512!=511)||!n_is_prime(q))continue;
  std::string qs=std::to_string(q);
  if(target){
   if(st.edges>=64||!edge_partners.insert(qs).second)continue;emit(ix,sg,{std::to_string(target),qs},"two_unknown");st.edges++;
  }else{emit(ix,sg,{qs},"one_unknown");knowledge.add(qs);st.newfacts++;}
 }
 checkpoint(true);std::ofstream done(prefix+".done.json");done<<"{\"status\":\"COMPLETE_SHARD\",\"target_recovered\":"<<(foundtarget?"true":"false")<<",\"records\":"<<st.records<<"}\n";
}
void verify(const std::string&input,const std::string&output){
 Field field;pari_init(16000000,65536);std::ifstream in(input);if(!in)throw std::runtime_error("missing verification input");
 std::string line;U checks=0,primechecks=0;fmpz_poly_t p;fmpz_poly_init(p);Z expected,actual,product,factor;
 while(std::getline(in,line)){if(line.empty())continue;std::istringstream s(line);std::string basis,ns;int terms,nfac;s>>basis>>ns>>terms>>nfac;int ix[16],sg[16];
  if(terms<1||terms>128)throw std::runtime_error("invalid proof support");
  fmpz_poly_zero(p);fmpz_poly_t term;fmpz_poly_init(term);
  for(int k=0;k<terms;k++){int index;std::string coefficient;s>>index>>coefficient;if(index<0||index>127)throw std::runtime_error("invalid coefficient index");
   Z z(coefficient);fmpz_poly_scalar_mul_fmpz(term,basis=="c"?field.c[index]:field.b[index],z.v);fmpz_poly_add(p,p,term);}
  fmpz_poly_clear(term);fmpz_poly_resultant(actual.v,field.b[128],p);fmpz_abs(actual.v,actual.v);fmpz_set_str(expected.v,ns.c_str(),10);
  if(!fmpz_equal(actual.v,expected.v))throw std::runtime_error("generic resultant disagreement");fmpz_one(product.v);pari_sp av=avma;
  for(int k=0;k<nfac;k++){std::string ps;unsigned e;s>>ps>>e;if(!isprime(strtoi(ps.c_str()))||!e)throw std::runtime_error("factor primality failed");
   primechecks++;fmpz_set_str(factor.v,ps.c_str(),10);for(unsigned a=0;a<e;a++)fmpz_mul(product.v,product.v,factor.v);}
  if(!fmpz_equal(product.v,actual.v))throw std::runtime_error("factor reconstruction failed");avma=av;checks++;
 }
 std::ofstream out(output);out<<"{\"status\":\"PASS\",\"generic_resultants\":"<<checks<<",\"proved_prime_checks\":"<<primechecks<<",\"cpu_seconds\":"<<cpu()<<"}\n";
}
void selftest(const std::string&targetfile,const std::string&output){
 Field f;std::mt19937_64 rng(829032);Z a,b;fmpz_poly_t p;fmpz_poly_init(p);U randomchecks=0,roots=0;
 for(int basis=0;basis<2;basis++)for(int j=0;j<100;j++){int ix[10],sg[10];int n=3+rng()%7;sample_terms(rng,ix,sg,n,false,true);f.polynomial(p,basis,ix,sg,n);f.norm(a.v,p);fmpz_poly_resultant(b.v,f.b[128],p);fmpz_abs(b.v,b.v);if(!fmpz_equal(a.v,b.v))throw std::runtime_error("tower selftest failed");randomchecks++;}
 std::ifstream in(targetfile);U q;while(in>>q){U alpha=root(q,rng);residues(q,alpha,0);residues(q,alpha,1);roots++;}
 Knowledge k("/dev/null");U ns=65537;while(!n_is_prime(ns)||(ns%512!=255&&ns%512!=257))ns+=2;
 Z nsq(std::to_string(ns)),split_square("65537");fmpz_mul(nsq.v,nsq.v,nsq.v);fmpz_mul(split_square.v,split_square.v,split_square.v);
 if(!strip_nonsplit_square(k,nsq.v)||!fmpz_is_one(nsq.v)||strip_nonsplit_square(k,split_square.v))throw std::runtime_error("nonsplit-square classifier");
 std::ofstream out(output);out<<"{\"status\":\"PASS\",\"tower_generic_comparisons\":"<<randomchecks<<",\"target_root_checks\":"<<roots<<",\"cpu_seconds\":"<<cpu()<<"}\n";
}
int main(int argc,char**argv){try{if(argc>1&&std::string(argv[1])=="search")search(argc,argv);else if(argc==4&&std::string(argv[1])=="verify")verify(argv[2],argv[3]);else if(argc==4&&std::string(argv[1])=="selftest")selftest(argv[2],argv[3]);else throw std::runtime_error("engine search/selftest/verify");return 0;}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 2;}}
