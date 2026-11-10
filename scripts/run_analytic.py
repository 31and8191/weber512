#!/usr/bin/env python3
"""Compute interval bounds using the paper's inputs."""
import argparse, json, subprocess
from fractions import Fraction
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def endpoint(text,key):
    row=next(s for s in text.splitlines() if s.startswith(key+'=['))
    return [Fraction(v.strip()) for v in row.split('[',1)[1].split(']',1)[0].split(',')]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('part',choices=['residue','weights','monoid','all'])
    p.add_argument('--out',type=Path,default=ROOT/'work/analytic');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    def run(name,argv):
        text=subprocess.check_output(list(map(str,argv)),text=True)
        (a.out/(name+'.log')).write_text(text);print(text,end='');return text
    if a.part in ('residue','all'):
        text=run('residue',[ROOT/'bin/residue',512,1000000000,192])
        assert endpoint(text,'residue')[1]<Fraction('.142')
        assert endpoint(text,'hR')[1]<Fraction('7.92e114')
    if a.part in ('weights','all'):
        for exponent in [13,20]:
            text=run('weight-'+str(exponent),[ROOT/'bin/friedman',128,2**(1023-2*exponent),256])
            bound=endpoint(text,'g')
            assert bound[0]>-Fraction('2e88') if exponent==13 else bound[0]>0
    if a.part in ('monoid','all'):
        text=run('monoid',[ROOT/'bin/friedman',128,2**1023,192,ROOT/'data/principal-primes.txt',10000000000,100000,ROOT/'data/ramified-prime.txt'])
        assert endpoint(text,'g')[0]>Fraction('4.416e103')
        assert 'prime_count=4737 ideal_generator_count=1' in text
    print(json.dumps(dict(status='PASS',part=a.part)))
if __name__=='__main__':main()
