#!/usr/bin/env python3
"""Check stored analytic endpoints and the paper's coarse negative allowance."""
from fractions import Fraction as F
from pathlib import Path
import argparse, json
from run_analytic import endpoint
ROOT=Path(__file__).resolve().parents[1]

def check_log_endpoints(d, directory):
    pairs=[('hR','residue.log','hR'),
           ('negative_kernel','weight-13.log','g'),
           ('positive_kernel','weight-20.log','g'),
           ('G_interval','monoid.log','g')]
    for field,filename,label in pairs:
        actual=endpoint((directory/filename).read_text(),label)
        if list(map(F,d[field]))!=actual:
            raise ValueError(f'Stored {field} endpoints do not match {filename}')
    residue=endpoint((directory/'residue.log').read_text(),'residue')
    if residue[1]>=F(d['r_upper']):
        raise ValueError('residue.log does not establish the recorded residue upper bound')
    return [field for field,_,_ in pairs]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analytic-dir',type=Path,default=ROOT/'results/analytic',
                        help='logs to compare exactly with the stored endpoints')
    args=parser.parse_args()
    d=json.loads((ROOT/'results/analytic/endpoints.json').read_text())
    matched=check_log_endpoints(d,args.analytic_dir)
    targets=list(map(int,(ROOT/'data/principal-primes.txt').read_text().split()))
    assert len(targets)==len(set(targets))==15900 and targets==sorted(targets)
    assert max(targets)==116692991 and len(targets)==d['used_split_primes']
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
    assert F(d['hR_upper'])/F(d['R_lower'])==F(d['h_upper'])==1000000000
    print(json.dumps(dict(status='PASS',split_primes=15900,principal_prime_ideals=128*15900+1,
                          negative_allowance=d['negative_allowance'],R_lower=d['R_lower'],h_upper=d['h_upper'],
                          matched_log_intervals=matched,residue_upper_checked=True,
                          scope='Exact log/endpoint agreement, endpoint arithmetic and small ideal-norm census; new interval calculations and principality replay are separate checks.'),indent=2))
def math_isqrt(n):
    from math import isqrt
    return isqrt(n)
if __name__=='__main__':main()
