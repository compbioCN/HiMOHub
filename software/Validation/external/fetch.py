from pathlib import Path
import csv,subprocess,gzip,hashlib
root=Path(__file__).resolve().parent
raw=root/'raw'
raw.mkdir(exist_ok=True)
for r in csv.DictReader(open(root/'sources.tsv'),delimiter='\t'):
 p=raw/r['filename']
 if not p.exists():
  subprocess.run(['curl','-fsSL','--retry','2','--max-time','1800',r['url'],'-o',str(p)],check=True)
 with gzip.open(p,'rb') as h:
  while h.read(1048576):pass
 if hashlib.sha256(p.read_bytes()).hexdigest()!=r['sha256']:
  raise ValueError('GEO archive changed. Check source version '+str(p))
