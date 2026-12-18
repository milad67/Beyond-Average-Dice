"""Audit the follow-up using exact decimal values and the printed column order."""
import csv
from collections import defaultdict, Counter
from decimal import Decimal as D
from pathlib import Path
from statistics import mean
p=Path(__file__).parent
def read(name):return list(csv.DictReader((p/(name+'.csv')).open(newline='')))
def save(name,rows):
 with (p/(name+'.csv')).open('w',newline='') as h:csv.writer(h).writerows(rows)
s={r['id']:r for r in read('../Search/screen')}
v=read('../Verification/batch91')
assert len(v)==len(set(r['sha256'] for r in v))==17
for r in v:
 t=s[r['id']]
 assert t['doi']==r['doi'] and t['status']==r['disposition']
assert {r['id'] for r in read('partial91')}=={r['id'] for r in v if r['disposition']!='paired'}
z=defaultdict(dict)
for r in read('source_rows_91'):
 k=(r['source'],r['arm']);m=''.join(dict(zip(r['printed_order'],r['printed_mask']))[i] for i in 'FNCT')
 assert r['FNCT']==m and m not in z[k]
 z[k][m]=[D(r[f]) for f in ('WT','TC','ET')]
assert len(z)==7 and all(set(x)=={format(i,'04b') for i in range(1,16)} for x in z.values())
n=0
for r in read('new_profiles'):
 k=r['source'],r['configuration']
 if k in z:
  m=''.join(r[i] for i in ('FLAIR','T1','T1ce','T2'))
  assert z[k][m]==[D(r[f]) for f in ('WT','TC','ET')]
  n+=1
assert n==105
n=0
for r in read('new_means'):
 k=r['record'],r['arm']
 if k in z:
  m=mean(x[['WT','TC','ET'].index(r['region'])] for x in z[k].values())
  assert abs(m-D(r['printed']))<=D(r['rounding_allowance']) and abs(m-D(r['from_cells']))<=D('.000005')
  n+=1
assert n==21
rows=[['source','remaining_FNCT','gain_noC','gain_withC','A']]
g={r['FNCT']:D(r['twin_ET'])-D(r['single_ET']) for r in read('incomplete91')}
assert len(g)==14 and '1111' not in g
for m in sorted(g):
 if m[2]=='0' and m!='1101':
  h=g[m[:2]+'1'+m[3]]
  rows.append(['S074',m,g[m],h,g[m]-h])
assert len(rows)==7
print('S074 six A values', [x[-1] for x in rows[1:]], 'mean',mean(x[-1] for x in rows[1:]))
save('partial_contexts91',rows)
rows=[['FNCT','BL','ME','SG','both','SG_without_ME','SG_with_ME','interaction']]
for m in sorted(z['S083','BL']):
 a,b,c,d=[z['S083',k][m][-1] for k in ('BL','ME','SG','ME + SG')]
 rows.append([m,a,b,c,d,c-a,d-b,d-b-c+a])
save('factorial91',rows)
print('S083 interactions, with and without T1ce',rows[-1][-1],rows[13][-1])
print('All 315 cells and 21 means checked. The partial and factorial summaries add no primary pairs.')
