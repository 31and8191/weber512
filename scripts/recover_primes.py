#!/usr/bin/env python3
"""Search for principality certificates starting from Miller's 11 published examples.
Save checkpoints after each wave and verify accepted norms and factorizations.
"""
import argparse, concurrent.futures, gzip, json, math, subprocess, time
from pathlib import Path
from check_principality import line, check_graph
ROOT=Path(__file__).resolve().parents[1]

def write_gzip(path,obj):
    temporary=path.with_suffix('.new')
    with gzip.open(temporary,'wt') as f:json.dump(obj,f,separators=(',',':'))
    temporary.replace(path)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--targets',type=Path,default=ROOT/'data/principal-primes.txt')
    p.add_argument('--out',type=Path,default=ROOT/'work/recovery')
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--seconds',type=int,default=35,help='Search CPU seconds per shard')
    p.add_argument('--waves',type=int,default=50,help='Maximum additional waves this invocation')
    p.add_argument('--seed',type=int,default=202611030000)
    a=p.parse_args()
    if not 1<=a.workers<=64 or not 1<=a.seconds<=120 or not 0<=a.waves<=10000:p.error('Invalid worker, shard or wave limit')
    targets=list(map(int,a.targets.read_text().split()))
    if targets!=sorted(set(targets)) or any(q%512 not in (1,511) for q in targets):p.error('Invalid target list')
    a.out.mkdir(parents=True,exist_ok=True)
    proofpath=a.out/'certificates.json.gz';statepath=a.out/'state.json';poolpath=a.out/'relations.json.gz'
    def load(path,default):
        if not path.exists():return default
        with gzip.open(path,'rt') as f:return json.load(f)
    accepted=load(proofpath,{})
    state=json.loads(statepath.read_text()) if statepath.exists() else dict(wave=0,attempts={},order=[])
    pool=load(poolpath,{})
    def replay(rows,label):
        for start in range(0,len(rows),64):
            batch=rows[start:start+64];inp=a.out/'replay-input.txt';out=a.out/'replay-receipt.json'
            inp.write_text('\n'.join(line(r) for r in batch)+'\n')
            subprocess.run([str(ROOT/'bin/prime-replay'),str(inp),str(out)],check=True)
            result=json.loads(out.read_text())
            if result['status']!='PASS' or result['norm_checks']!=len(batch):raise ValueError('Incomplete norm replay')
        (a.out/'replay-input.txt').unlink(missing_ok=True)
    def save():
        # The graph check covers target rational primes and all dependencies;
        # factor primality and exact norms are established by replay above.
        known=check_graph(accepted,[],state['order'])
        write_gzip(proofpath,accepted);write_gzip(poolpath,pool)
        statepath.write_text(json.dumps(state,indent=2)+'\n')
        (a.out/'proof-order.json').write_text(json.dumps(state['order'])+'\n')
        missing=sorted(set(targets)-known)
        (a.out/'missing.txt').write_text(''.join(str(q)+'\n' for q in missing))
        result=dict(status='COMPLETE' if not missing else 'CHECKPOINT',targets=len(targets),recovered=len(targets)-len(missing),missing=len(missing),certificate_nodes=len(accepted),wave=state['wave'])
        (a.out/'SUMMARY.json').write_text(json.dumps(result,indent=2)+'\n')
        return missing,result
    if not accepted:
        seeds=json.loads((ROOT/'data/principality/public-miller-seeds.json').read_text())
        initial={'2':dict(basis='b',coeff=[[1,1]],norm='2',factors=[['2',1]])}
        initial.update({q:seeds[q] for q in sorted(seeds,key=int)})
        replay(list(initial.values()),'seeds');accepted.update(initial);state['order']=list(initial)
    else:
        # Resume verifies the checkpoint rather than trusting an edited file.
        check_graph(accepted,[],state['order']);replay(list(accepted.values()),'resume')
    missing,result=save()
    for _ in range(a.waves):
        if not missing:break
        wave=state['wave'];state['wave']+=1
        snapshot=a.out/'known.txt';snapshot.write_text(''.join(str(q)+'\n' for q in sorted(map(int,accepted))))
        jobs=[];random_wave=wave in (0,3,8,16,32) or wave%16==0
        attempts=state['attempts'];ordered=sorted(missing,key=lambda q:(attempts.get(str(q),0),q))
        number=min(64,max(a.workers,8)) if random_wave else min(len(ordered),max(a.workers,8))
        chosen=[ordered[min(len(ordered)-1,k*len(ordered)//number)] for k in range(number)] if not random_wave else [0]*number
        for k,target in enumerate(chosen):
            trial=attempts.get(str(target),0);basis='c' if (trial+wave+k)%3!=2 else 'b'
            terms=([4,5,6,7,8][k%5] if random_wave else [6,7,6,8][(trial+wave)%4])
            mode=('random2' if k%7==0 else 'random') if random_wave else 'target'
            name=f'wave-{wave}-job-{k}';prefix=a.out/name
            command=[str(ROOT/'bin/prime-search'),'search',mode,basis,str(terms),str(a.seed+wave*1000+k),str(a.seconds),'300',str(target),'1e24' if terms<=6 else '1e28',str(snapshot),str(prefix),name]
            jobs.append((command,prefix));attempts[str(target)]=trial+1
        def run(job):
            command,prefix=job
            subprocess.run(command,check=True,timeout=340)
            rows=[json.loads(s) for s in prefix.with_suffix('.jsonl').read_text().splitlines() if s]
            prefix.with_suffix('.jsonl').unlink()
            return rows
        with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers) as executor:
            for rows in executor.map(run,jobs):
                for r in rows:
                    if math.prod(int(q)**e for q,e in r['factors'])!=int(r['norm']):raise ValueError('Search factor product mismatch')
                    pool.setdefault(r['norm'],r)
        known=set(map(int,accepted));proposals={};progress=True
        while progress:
            progress=False
            for r in pool.values():
                unknown=[(int(q),e) for q,e in r['factors'] if (int(q)==2 or int(q)%512 in (1,511)) and int(q) not in known]
                if len(unknown)==1 and unknown[0][1]==1:
                    q=unknown[0][0];known.add(q);proposals[str(q)]=r;progress=True
        replay(list(proposals.values()),f'wave-{wave}')
        accepted.update(proposals);state['order'].extend(proposals)
        pool={n:r for n,r in pool.items() if any((int(q)==2 or int(q)%512 in (1,511)) and int(q) not in known for q,e in r['factors'])}
        missing,result=save();print(json.dumps(result),flush=True)
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
