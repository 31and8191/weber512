#!/usr/bin/env python3
"""Independent exact Python replay, with power/prime-certificate memoization.
The arithmetic is Python arbitrary precision; no C++ generator is imported.
"""
import collections,gzip,hashlib,json,math,pathlib,sys,time
BOUND=2876682406859953997
UPPER_EXCLUSIVE=45000000000
SMALL=bytearray(b'\1')*(math.isqrt(UPPER_EXCLUSIVE-1)+1);SMALL[:2]=b'\0\0'
for r in range(2,math.isqrt(len(SMALL)-1)+1):
 if SMALL[r]:SMALL[r*r::r]=b'\0'*len(SMALL[r*r::r])
PRIMES=[i for i,b in enumerate(SMALL) if b]
def isprime(q):
 if q<2:return False
 for r in PRIMES:
  if r*r>q:return True
  if q%r==0:return q==r
 assert math.isqrt(q)<len(SMALL);return True
def candidates(lo,hi):
 a=bytearray(b'\1')*(hi-lo)
 for r in PRIMES:
  if r*r>=hi:break
  start=max(r*r,((lo+r-1)//r)*r)-lo
  if start<len(a):a[start::r]=b'\0'*len(a[start::r])
 return [q for q in range(max(lo,1000000001),hi) if a[q-lo] and q%128==1 and 1000000000<q<UPPER_EXCLUSIVE]
def check(d):
 q=d['q'];assert isprime(q)
 degree=d['degree'];D=d['D'];eta=tuple(d['eta']);assert degree in (1,2) and degree==(1 if q%128==1 else 2)
 if degree==2:assert pow(D,(q-1)//2,q)==q-1
 else:assert D==0 and eta[1]==0
 def mult(x,y):return ((x[0]*y[0]+D*x[1]*y[1])%q,(x[0]*y[1]+x[1]*y[0])%q)
 powers=[(1,0)]
 for i in range(128):powers.append(mult(powers[-1],eta))
 assert powers[128]==(1,0) and powers[64]==(q-1,0)
 traces=[]
 for i in range(128):
  x=powers[i];y=powers[i*q%128] if degree==2 else (0,0)
  assert (x[1]+y[1])%q==0;traces.append((x[0]+y[0])%q)
 assert sum(traces)%q==0
 pending=set(range(1,128,2));representatives=set()
 while pending:
  j=min(pending);orbit=set();a=j
  while a not in orbit:orbit.add(a);a=a*q%128
  assert len(orbit)==degree and orbit<=pending
  pending-=orbit;representatives.add(j)
 assert len(representatives)==64//degree
 witnessed=set();prime_cache=set();xi_cache={}
 for w in d['witnesses']:
  j,p,k,z,U,W=(w[n] for n in ('j','p','k','z','U','W'))
  assert j in representatives and j not in witnessed and 0<U<p and 0<W<p and 0<z<p
  assert p==512*q*k+1 and k>0 and (512*q)**2>p
  proof=(p,w['a2'],w['aq'])
  if proof not in prime_cache:
   for factor,base in ((2,w['a2']),(q,w['aq'])):
    assert pow(base,p-1,p)==1 and math.gcd(pow(base,(p-1)//factor,p)-1,p)==1
   prime_cache.add(proof)
  key=(p,z)
  if key not in xi_cache:
   assert pow(z,512,p)==1 and pow(z,256,p)==p-1
   xi_cache[key]=[(2-pow(z,pow(5,i,512),p)-pow(z,-pow(5,i,512),p))%p for i in range(128)]
   assert all(xi_cache[key])
  coeff=[traces[j*i%128] for i in range(128)]
  assert sum(coeff)%q==0;coeff[0]=-sum(coeff[1:]);assert sum(coeff)==0
  u=1
  for x,c in zip(xi_cache[key],coeff):u=u*pow(x,c,p)%p
  assert u==U and pow(U,(p-1)//q,p)==W and W!=1 and pow(W,q,p)==1
  witnessed.add(j)
 assert set(d['unresolved'])==representatives-witnessed
 return dict(q=q,residue=q%128,orbits=len(witnessed),unresolved=len(d['unresolved']))
def replay(root,lo,hi):
 started=time.monotonic();cpu=time.process_time();expected=candidates(lo,hi);seen=[];counts=collections.Counter();orbits=0;unresolved=0;digest=hashlib.sha256()
 with (root/'records.jsonl').open('rb') as f:
  for line in f:
   d=json.loads(line);row=check(d);seen.append(row['q']);counts[row['residue']]+=1;orbits+=row['orbits'];unresolved+=row['unresolved'];digest.update((str(row['q'])+'\n').encode())
 assert seen==expected,'exact prime-enumeration mismatch';assert unresolved==0,'unresolved faithful orbit'
 result=dict(status='PASS',lo=lo,hi=hi,candidates=len(seen),counts=dict(counts),orbits=orbits,unresolved=unresolved,census_sha256=digest.hexdigest(),records_sha256=hashlib.sha256((root/'records.jsonl').read_bytes()).hexdigest(),cpu_seconds=time.process_time()-cpu,wall_seconds=time.monotonic()-started)
 (root/'REPLAY.json').write_text(json.dumps(result,indent=2)+'\n');return result
if __name__=='__main__':print(json.dumps(replay(pathlib.Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))))
