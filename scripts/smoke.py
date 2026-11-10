#!/usr/bin/env python3
"""Small reproduction checks, including rejection of corrupted evidence."""
import copy, importlib.util, json, subprocess, tempfile
from pathlib import Path
from check_principality import check_graph, line, read_records
ROOT=Path(__file__).resolve().parents[1]

def main():
    spec=importlib.util.spec_from_file_location('fk_replay',ROOT/'fk/replay.py')
    fk=importlib.util.module_from_spec(spec);spec.loader.exec_module(fk)
    for path in sorted((ROOT/'data/fk-samples').glob('*.json')):
        row=json.loads(path.read_text());assert fk.check(row)['unresolved']==0
    row=copy.deepcopy(row);row['witnesses'][0]['W']=1
    try:fk.check(row)
    except AssertionError:pass
    else:raise AssertionError('Corrupt FK witness was accepted')
    records=read_records(ROOT/'data/principality/certificates.json.gz')
    order=json.loads((ROOT/'data/principality/proof-order.json').read_text())
    targets=list(map(int,(ROOT/'data/principal-primes.txt').read_text().split()))
    check_graph(records,targets,order)
    bad=copy.deepcopy(records);bad[order[0]]['factors'][0][1]+=1
    try:check_graph(bad,targets,order)
    except ValueError:pass
    else:raise AssertionError('Corrupt norm factorization was accepted')
    with tempfile.TemporaryDirectory(prefix='weber512-smoke-') as tmp:
        tmp=Path(tmp)
        # A wrong claimed norm must fail the separate native arithmetic check.
        r=copy.deepcopy(records['2']);r['norm']='3';r['factors']=[['3',1]]
        (tmp/'bad.txt').write_text(line(r)+'\n')
        result=subprocess.run([str(ROOT/'bin/prime-replay'),str(tmp/'bad.txt'),str(tmp/'bad.json')],capture_output=True)
        assert result.returncode!=0
        subprocess.run(['python3','-B',str(ROOT/'scripts/run_fk.py'),'--lo','1000000000','--hi','1000004096','--out',str(tmp/'fk-low')],check=True)
        subprocess.run(['python3','-B',str(ROOT/'scripts/run_fk.py'),'--lo','44003367762','--hi','44003371858','--out',str(tmp/'fk-high')],check=True)
        subprocess.run(['python3','-B',str(ROOT/'scripts/recover_primes.py'),'--waves','1','--seconds','1','--out',str(tmp/'recovery')],check=True)
    print(json.dumps(dict(status='PASS',checks=['3 historical FK examples','corrupt FK witness rejection','full principality graph','corrupt factorization rejection','wrong norm rejection','fresh low/high FK batches and independent census','short independent search and fresh seed/proof replay']),indent=2))
if __name__=='__main__':main()
