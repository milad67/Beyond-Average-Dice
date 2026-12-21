"""Reproduce descriptive results. Run after expand.py and robustness.py."""
from pathlib import Path
import csv,collections as c,statistics as s
from decimal import Decimal as D
p=Path(__file__).parent
def read(n):return list(csv.DictReader((p/(n+'.csv')).open()))
def write(n,r):
 with (p/(n+'.csv')).open('w',newline='') as f:csv.writer(f).writerows(r)
regions=['WT','TC','ET'];seqs=['FLAIR','T1','T1ce','T2']
r=read('expanded_results');z=read('expanded_regions')
assert len(z)==54*12
tbl=[['region','sequence','pairs','reports','wins','events','increases_gt1_among_wins','events_mean','all_pairs_opposite']]
for a in regions:
 for b in seqs:
  q=[x for x in z if (x['region'],x['sequence'])==(a,b)]
  w=[x for x in q if int(x['all_gain'])]
  assert len(q)==len(set(x['pair'] for x in q))==54
  tbl.append([a,b,len(q),len(set(x['source'] for x in q)),len(w),sum(D(x['increase'])>0 for x in w),sum(D(x['increase'])>1 for x in w),sum(D(x['mean_increase'])>0 for x in w),sum(D(x['increase'])*D(x['mean_increase'])<0 for x in q)])
write('regional10',tbl)
g=c.defaultdict(dict)
for x in read('expanded_cells_ET'):g[x['pair']][x['FNCT']]=D(x['base_ET'])
groups=c.defaultdict(list)
for x in r:
 v=g[x['pair']];assert len(v)==15
 groups[tuple(v[k] for k in sorted(v))].append(x)
tab=[['rule','pairs','reference_groups','wins','events','conditional','equal_group_conditional']]
def summary(rule,ids):
 a=c.defaultdict(list)
 for k,v in groups.items():
  for x in v:
   if x['pair'] in ids:a[k].append(x)
 wins=[x for v in a.values() for x in v if x['all_gain']=='1']
 ratios=[s.mean(int(x['event']) for x in v if x['all_gain']=='1') for v in a.values() if any(int(x['all_gain']) for x in v)]
 tab.append([rule,len(ids),len(a),len(wins),sum(int(x['event']) for x in wins),s.mean(int(x['event']) for x in wins),s.mean(ratios)])
for name in ['none']+sorted({x['reference'].replace(' control','') for x in r}):
 summary('omit reference '+name,[x['pair'] for x in r if x['reference'].replace(' control','')!=name])
for name in ['RFNet','mmFormer','M2FTrans']:
 drop={tuple(sorted(g[x['pair']].items())) for x in r if name in x['reference']}
 summary('omit '+name+' and matches',[x['pair'] for x in r if tuple(sorted(g[x['pair']].items())) not in drop])
write('group10',tab)
write('reference10',[['group','n','ids','reports','wins','events']]+[[i,len(v),' '.join(x['pair'] for x in v),' '.join(sorted(set(x['source'] for x in v))),sum(int(x['all_gain']) for x in v),sum(int(x['event']) for x in v)] for i,v in enumerate(groups.values(),1)])
t=[['source','year','model','region','mean','minimum','full','L_F','L_N','L_C','L_T','C_F','C_N','C_C','C_T']]
m=c.defaultdict(dict)
for x in read('single10'):m[x['source'],x['year'],x['name']][int(x['FNCT'],2)]=x
for key,d in m.items():
 assert set(d)==set(range(1,16))
 for a in regions:
  u={k:D(v[a]) for k,v in d.items()};bits=[8,4,2,1]
  t.append([*key,a,round(s.mean(u.values()),4),min(u.values()),u[15],*[u[15]-u[15-b] for b in bits],*[round(s.mean(u[k+b]-u[k] for k in u if not k&b),4) for b in bits]])
write('LC10',t)
