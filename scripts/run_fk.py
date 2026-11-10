#!/usr/bin/env python3
"""Generate and independently replay FK witnesses in bounded-size batches."""
import argparse, concurrent.futures, hashlib, importlib.util, json, subprocess, tempfile, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('fk_replay',ROOT/'fk/replay.py')
replay=importlib.util.module_from_spec(spec);spec.loader.exec_module(replay)

def batch(job):
    lo,hi,outdir,identity,keep=job
    receipt=outdir/f'{lo}-{hi}.json'
    if receipt.exists():
        row=json.loads(receipt.read_text())
        if row.get('status')=='PASS' and row.get('lo')==lo and row.get('hi')==hi and row.get('source_identity')==identity:return row
        raise ValueError('Existing receipt has different inputs: '+str(receipt))
    def execute(folder):
        subprocess.run([str(ROOT/'bin/fk-generate'),str(folder),str(lo),str(hi)],check=True,stdout=subprocess.DEVNULL)
        row=replay.replay(folder,lo,hi);row['source_identity']=identity
        receipt.write_text(json.dumps(row,indent=2)+'\n');return row
    if keep:
        folder=outdir/f'witnesses-{lo}-{hi}';folder.mkdir(exist_ok=True);return execute(folder)
    with tempfile.TemporaryDirectory(prefix='fk-',dir=outdir) as temporary:return execute(Path(temporary))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lo',type=int);p.add_argument('--hi',type=int)
    p.add_argument('--full',action='store_true',help='Reproduce the full range; substantial computation')
    p.add_argument('--width',type=int,default=1000000)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--keep-witnesses',action='store_true')
    p.add_argument('--out',type=Path,default=ROOT/'work/fk');a=p.parse_args()
    if a.full:
        if a.lo is not None or a.hi is not None:p.error('--full cannot be combined with --lo/--hi')
        a.lo,a.hi=1000000000,45000000000
    if a.lo is None or a.hi is None:p.error('Specify --lo and --hi, or --full')
    if not 1000000000<=a.lo<a.hi<=45000000000:p.error('Require 1e9 <= lo < hi <= 45e9')
    if not 1<=a.width<=10000000 or not 1<=a.workers<=64:p.error('Width must be 1..10000000 and workers 1..64')
    a.out.mkdir(parents=True,exist_ok=True)
    identity={str(file.relative_to(ROOT)):hashlib.sha256(file.read_bytes()).hexdigest() for file in [ROOT/'bin/fk-generate',ROOT/'fk/replay.py']}
    intervals=((lo,min(lo+a.width,a.hi),a.out,identity,a.keep_witnesses) for lo in range(a.lo,a.hi,a.width))
    # Keep only one outstanding batch per worker, even for the full range.
    count=orbits=batches=0;started=time.monotonic()
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as pool:
        pending=set()
        for _ in range(a.workers):
            interval=next(intervals,None)
            if interval:pending.add(pool.submit(batch,interval))
        while pending:
            done,pending=concurrent.futures.wait(pending,return_when=concurrent.futures.FIRST_COMPLETED)
            for future in done:
                row=future.result();count+=row['candidates'];orbits+=row['orbits'];batches+=1
                interval=next(intervals,None)
                if interval:pending.add(pool.submit(batch,interval))
    census=int(subprocess.check_output([str(ROOT/'bin/fk-census'),'-',str(a.lo),str(a.hi)],text=True))
    if census!=count or orbits!=64*count:raise ValueError('Independent progression-census disagreement')
    result=dict(status='PASS',lo=a.lo,hi=a.hi,prime_count=count,character_tests=orbits,batches=batches,
                elapsed_wall_seconds=time.monotonic()-started,source_identity=identity)
    if a.full and count!=29146401:raise ValueError('Full-range count mismatch')
    (a.out/'SUMMARY.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
