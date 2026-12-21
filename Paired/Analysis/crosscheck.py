"""Recompute the main outcomes by exact rational arithmetic, independently of paired_update.py."""
import csv,collections,itertools
from fractions import Fraction as Q
from pathlib import Path
p=Path(__file__).parent
def read(n):return list(csv.DictReader((p/(n+'.csv')).open()))
grids=collections.defaultdict(dict)
for x in read('subsets')+read('new_profiles'):
 key=x['source'],x['BraTS'],x['configuration']
 k=''.join(x[i] for i in ['FLAIR','T1','T1ce','T2'])
 grids[key][k]=tuple(Q(x[z]) for z in ('WT','TC','ET'))
ar=read('pair_index')+read('new_pairs')
reports=read('all_printed_results')
assert len(reports)==len(ar)
A=[]
for ix,(row,ref) in enumerate(zip(ar,reports),1):
 s=row['source'];year=row['BraTS']
 x,y=(grids[s,year,row[k]] for k in ('reference','variant'))
 assert len(x)==len(y)==15 and set(x)==set(y)
 l0=x['1111'][2]-x['1101'][2]
 l1=y['1111'][2]-y['1101'][2]
 pos=sum(x[k][2]<y[k][2] for k in x)
 def C(z):return sum(z[m][2]-z[m[:2]+'0'+m[-1]][2] for m in z if m[2]=='1' and m!='0010')/7
 assert int(ref['wins'])==pos and l1-l0==Q(ref['increase']) and abs(float(C(y)-C(x))-float(ref['mean_increase']))<1e-6
 A.append((ix,s,pos==15,l1>l0,tuple(x[k][2] for k in sorted(x)),l1-l0))
def stats(t):
 w=[r for r in t if r[2]]
 return (len(t),len(set(r[1] for r in t)),len(w),sum(r[3] for r in w),sum(r[5]>1 for r in w))
extra=[]
for a in [A[:26],A[:40],A[:48],A[:54],A]:
 for k in ['all','across_only','any_duplicate','unique_family','first','last']:
  if k=='all':v=a
  elif k in ['first','last']:
   v=list({r[4]:r for r in (reversed(a) if k=='first' else a)}.values())
  else:
   v=[r for r in a if not any(r[0]!=q[0] and q[4]==r[4] and (q[1]!=r[1] or k=='any_duplicate') for q in a)]
   if k=='unique_family':
    v=[r for r in v if r[0] not in [29,30,32,33,39,49,50,52,58,60]]
  extra.append([len(a),k,*stats(v),' '.join(str(r[0]) for r in a if r not in v)])
assert stats(A[:40])==(40,13,19,8,3)
assert stats(A[:26])==(26,8,13,6,2)
assert len(A)==61
with (p/'cluster_check.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow('scope rule n reports wins events events_above_one removed'.split());w.writerows(extra)
for n,g in [(26,'results'),(54,'expanded_results'),(61,'all_printed_results')]:
 assert len(read(g))==n
 for r,other in zip(A[:n],read(g)):assert int(other['event'])==int(r[2] and r[3])
print('All 61 differences, matched means, counts and signs reproduced.')
