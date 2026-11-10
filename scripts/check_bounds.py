#!/usr/bin/env python3
"""Check stored analytic endpoints and the paper's coarse negative allowance."""
from fractions import Fraction as F
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]

def main():
    d=json.loads((ROOT/'results/analytic/endpoints.json').read_text())
    targets=list(map(int,(ROOT/'data/principal-primes.txt').read_text().split()))
    assert len(targets)==len(set(targets))==4737 and targets==sorted(targets)
    assert int(d['discriminant'])==2**1023 and d['degree']==128
    assert set([3583,5119,6143,7681,8191])<=set(targets)
    # Enumerate all possible odd prime-ideal norms <=8192 from residue degrees.
    small=[]
    for p in range(3,8193,2):
        if any(p%r==0 for r in range(3,math_isqrt(p)+1,2)):continue
        f=1
        while pow(p,f,512) not in (1,511):f+=1
        if p**f<=8192:small.append((p,f))
    assert small==[(p,1) for p in [3583,5119,6143,7681,8191]]
    assert 3583**2>2**20
    assert F(d['negative_kernel'][0])>-F('2e88')
    assert F(d['positive_kernel'][0])>0
    assert 128*2**20*F('2e88')<F(d['negative_allowance'])
    assert F(d['G_interval'][0])>F(d['G_lower'])
    assert F(d['hR'][1])<F(d['hR_upper'])
    assert 4*(F(d['G_lower'])-F(d['negative_allowance']))>F(d['R_lower'])
    assert F(d['hR_upper'])/F(d['R_lower'])==F(d['h_upper'])==45000000000
    fk=json.loads((ROOT/'results/fk/summary.json').read_text())
    assert fk['prime_count']*64==fk['character_tests']==1865369664
    print(json.dumps(dict(status='PASS',split_primes=4737,principal_prime_ideals=128*4737+1,
                          negative_allowance=d['negative_allowance'],R_lower=d['R_lower'],h_upper=d['h_upper'],
                          scope='Exact endpoint arithmetic and small ideal-norm census; not a fresh interval integral or full FK replay.'),indent=2))
def math_isqrt(n):
    from math import isqrt
    return isqrt(n)
if __name__=='__main__':main()
