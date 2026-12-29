"""Minimal local file adapter for promoter peak counts."""
from pathlib import Path
import collections, csv, gzip
import numpy as np
D=Path(__file__).resolve().parent
def read(name):
    with (D/name).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
def files(number):
    return [r for r in read("peak_files.tsv") if "GEO/GSE"+number in r["projects"].split("|")]
def op(record):
    p=D/record['path']
    with p.open('rb') as f:
        packed=f.read(2)==b'\x1f\x8b'
    return (gzip.open if packed else open)(p,'rt')

def loadref(build):
 ref=read('tables/reference'+str(build)+'.tsv')
 ref=sorted(ref,key=lambda r:(r['chr'],int(r['tss'])))
 ch=np.array([r['chr']for r in ref]);center=np.array([int(r['tss'])for r in ref])
 return ref,{k:(np.flatnonzero(ch==k),center[ch==k])for k in sorted(set(ch))}
def signals(r):
 chrom=collections.defaultdict(list)
 with op(r)as f:
  for l in f:
   if not l.startswith('chr'):continue
   x=l.split('\t');a,b=int(x[1]),int(x[2]);assert b>a>=0;chrom[x[0]].append((a,b))
 # Count promoter overlaps using half-open coordinates.
 ref,indices=refs[19 if 'GSE112654' in r['projects'] else 38]
 hits=np.zeros(len(ref),int)
 for k,seq in chrom.items():
  if k not in indices:continue
  i,t=indices[k];start,end=np.asarray(seq).T
  hits[i]=np.searchsorted(np.sort(start),t+1001)-np.searchsorted(np.sort(end),t-1000,side='right')
 assert np.all(hits>=0) and np.sum(hits)>0
 return hits,sum(len(v) for v in chrom.values())
