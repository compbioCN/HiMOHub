"""Re-score all 360 stored answers and check task-level and summary data. No inference endpoint required."""
import sys,csv,hashlib,json
from pathlib import Path
D=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError('Run without -O to enable verification.')
from check_gold import verify,evaluate,load
from scipy.stats import binomtest,false_discovery_control
import numpy as np
questions,keys=verify()
def table(f):
 with f.open(encoding='utf-8') as handle: return list(csv.DictReader(handle,delimiter='\t'))
sc={};pv=[]
for mode in ('rules','team','single'):
 path=D/'predictions'/mode
 r=evaluate(questions,keys,load(path.with_suffix('.jsonl')),False)
 assert [{k:str(v)for k,v in x.items()}for x in r]==table(path.with_suffix('.tsv'))
 sc[mode]={v['id']:int(v['correct'])for v in r}
 print(mode,sum(sc[mode].values()),len(sc[mode]))
pairs=table(D/'comparisons.tsv')
for x in pairs:
 a,b=x['first'],x['second']
 d=np.array([sc[a][k]-sc[b][k] for k in sorted(sc[a])]);p=binomtest(sum(d>0),sum(d!=0)).pvalue
 ci=np.percentile(np.random.default_rng(2901).choice(d,(20000,len(d))).mean(1),[2.5,97.5])
 np.testing.assert_allclose([p,d.mean(),*ci],[float(x[k])for k in ['p','difference','lo','hi']],atol=1e-10)
 pv.append(p)
np.testing.assert_allclose(false_discovery_control(pv),[float(x['q'])for x in pairs])
print('Verified frozen references, individual scores and paired comparisons.')

