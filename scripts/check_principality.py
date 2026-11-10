#!/usr/bin/env python3
"""Check the proof graph and replay every exact norm/factorization using PARI."""
import argparse, gzip, hashlib, json, math, subprocess, tempfile
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]

def read_records(path):
    with gzip.open(path, 'rt') as f: return json.load(f)

def check_graph(records, targets, order):
    if len(order) != len(set(order)) or set(order) != set(records):
        raise ValueError('Proof order must contain each certificate exactly once')
    known=set()
    for key in order:
        p=int(key); row=records[key]
        if row['basis'] not in ('b','c') or int(row['norm'])<2:
            raise ValueError('Invalid basis or norm')
        indices=[i for i,c in row['coeff']]
        if not 1<=len(indices)<=128 or len(indices)!=len(set(indices)) or any(type(i)!=int or not 0<=i<128 for i in indices):
            raise ValueError('Invalid coefficient indices')
        if any(type(c)!=int or c==0 for i,c in row['coeff']):
            raise ValueError('Invalid coefficient')
        factors=[(int(q),e) for q,e in row['factors']]
        if len({q for q,e in factors})!=len(factors) or any(q<2 or type(e)!=int or e<1 for q,e in factors):
            raise ValueError('Invalid factorization')
        if math.prod(q**e for q,e in factors)!=int(row['norm']):
            raise ValueError('Incomplete factorization')
        unknown=[(q,e) for q,e in factors if (q==2 or q%512 in (1,511)) and q not in known]
        if unknown != [(p,1)]:
            raise ValueError(f'Invalid principality deduction for {p}: {unknown}')
        known.add(p)
    if not set(targets)<=known: raise ValueError('Missing target proof')
    return known

def line(row):
    parts=[row['basis'],row['norm'],str(len(row['coeff'])),str(len(row['factors']))]
    for i,c in row['coeff']: parts += [str(i),str(c)]
    for q,e in row['factors']: parts += [str(q),str(e)]
    return ' '.join(parts)

def verify(records, targets, order, binary, outdir):
    check_graph(records,targets,order)
    outdir.mkdir(parents=True,exist_ok=True)
    checks=primes=0
    for start in range(0,len(order),64):
        batch=order[start:start+64]
        text='\n'.join(line(records[p]) for p in batch)+'\n'
        with tempfile.TemporaryDirectory(prefix='norm-') as temporary:
            inp=Path(temporary)/'input.txt';out=Path(temporary)/'receipt.json'
            inp.write_text(text)
            subprocess.run([str(binary),str(inp),str(out)],check=True)
            receipt=json.loads(out.read_text())
        if receipt['status']!='PASS' or receipt['norm_checks']!=len(batch):
            raise ValueError('Incomplete native replay')
        checks+=receipt['norm_checks'];primes+=receipt['proved_factor_checks']
        receipt['input_sha256']=hashlib.sha256(text.encode()).hexdigest()
        (outdir/f'batch-{start//64:03d}.json').write_text(json.dumps(receipt,indent=2)+'\n')
    result=dict(status='PASS',targets=len(targets),certificate_nodes=len(records),norm_checks=checks,proved_factor_checks=primes,
                premises='Proper intermediate fields have class number1; no assumed split-prime or Miller-seed principality.',
                replay_binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    (outdir/'SUMMARY.json').write_text(json.dumps(result,indent=2)+'\n')
    return result

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--certificates',type=Path,default=ROOT/'data/principality/certificates.json.gz')
    a.add_argument('--order',type=Path,default=ROOT/'data/principality/proof-order.json')
    a.add_argument('--targets',type=Path,default=ROOT/'data/principal-primes.txt')
    a.add_argument('--binary',type=Path,default=ROOT/'bin/prime-replay')
    a.add_argument('--out',type=Path,default=ROOT/'work/principality-replay')
    args=a.parse_args();targets=list(map(int,args.targets.read_text().split()))
    if targets!=sorted(set(targets)) or any(p%512 not in (1,511) for p in targets):raise ValueError('Invalid target list')
    print(json.dumps(verify(read_records(args.certificates),targets,json.loads(args.order.read_text()),args.binary.resolve(),args.out),indent=2))
if __name__=='__main__':main()
