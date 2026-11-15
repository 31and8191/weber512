#!/usr/bin/env python3
"""Check rejection of corrupt certificates and a short seed-based search."""
import copy,json,subprocess,tempfile
from pathlib import Path
from check_principality import check_graph,line,read_records
ROOT=Path(__file__).resolve().parents[1]
def main():
 records=read_records(ROOT/'data/principality/certificates.json.gz')
 order=json.loads((ROOT/'data/principality/proof-order.json').read_text())
 targets=list(map(int,(ROOT/'data/principal-primes.txt').read_text().split()))
 check_graph(records,targets,order)
 bad=copy.deepcopy(records);bad[order[0]]['factors'][0][1]+=1
 try:check_graph(bad,targets,order)
 except ValueError:pass
 else:raise AssertionError('Corrupt factorization accepted')
 badorder=order[1:]+order[:1]
 try:check_graph(records,targets,badorder)
 except ValueError:pass
 else:raise AssertionError('Out-of-order dependency accepted')
 with tempfile.TemporaryDirectory(prefix='weber512-smoke-') as temporary:
  tmp=Path(temporary)
  wrong=copy.deepcopy(records['2']);wrong['norm']='3';wrong['factors']=[['3',1]]
  # Constant elements must reach the norm and primality checks as polynomials.
  for basis in ('b','c'):
   row=dict(basis=basis,coeff=[[0,4]],norm=str(4**128),factors=[['2',256]])
   inp=tmp/('constant-'+basis+'.txt');out=tmp/('constant-'+basis+'.json')
   inp.write_text(line(row)+'\n')
   result=subprocess.run([str(ROOT/'bin/prime-replay'),str(inp),str(out)],capture_output=True)
   assert result.returncode==0 and out.exists(), 'Valid constant element rejected: '+result.stderr.decode(errors='replace')
   receipt=json.loads(out.read_text())
   assert receipt['status']=='PASS' and receipt['norm_checks']==1 and receipt['proved_factor_checks']==1, 'Incomplete constant-element replay'
  composite=dict(basis='b',coeff=[[0,4]],norm=str(4**128),factors=[['4',128]])
  for name,row,code,message in [('wrong-norm',wrong,6,b'PARI norm mismatch'),('composite-factor',composite,7,b'factor primality failure')]:
   inp=tmp/(name+'.txt');out=tmp/(name+'.json');inp.write_text(line(row)+'\n')
   result=subprocess.run([str(ROOT/'bin/prime-replay'),str(inp),str(out)],capture_output=True)
   assert result.returncode==code and message in result.stderr and not out.exists(), 'Unexpected corrupt-certificate result: '+result.stderr.decode(errors='replace')
  subprocess.run(['python3','-B',str(ROOT/'scripts/recover_primes.py'),'--waves','1','--seconds','1','--workers','1','--out',str(tmp/'recovery')],check=True)
 print(json.dumps(dict(status='PASS',checks=['full principality graph','corrupt factorization rejection','out-of-order dependency rejection','valid constant elements in both bases','wrong norm rejection with expected error','composite factor rejection with expected error','short seed-based search with exact replay']),indent=2))
if __name__=='__main__':main()
