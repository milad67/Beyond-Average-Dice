"""Run with the path to a filled copy of blind.csv as the only argument."""
import csv,sys
from pathlib import Path
from decimal import Decimal
p=Path(__file__).parent
def read(f):
 with f.open(encoding='utf-8-sig',newline='') as h:
  rows=list(csv.DictReader(h))
 d={r['code']:r for r in rows}
 if len(d)!=len(rows): raise ValueError('Duplicate row codes')
 return d
ref=read(p/'blind.csv'); key=read(p/'key.csv'); other=read(Path(sys.argv[1]))
if set(ref)!=set(other) or set(ref)!=set(key):raise ValueError('Changed or missing codes')
missing=0;bad=0;ok=0
for k,t in ref.items():
 for f in t:
  v=other[k][f].strip()
  if f not in ('ET','WT','TC'):
   if t[f].strip()!=v:raise ValueError(f'Check {k} {f}')
  elif not v:missing+=1
  elif Decimal(v)!=Decimal(key[k][f]):
   print(k,f,v,key[k][f],sep=',');bad+=1
  else:ok+=1
print('Matching',ok,'missing',missing,'different',bad)
sys.exit(int(bool(missing+bad)))
