"""Independent rational-arithmetic checks and sensitivity analyses."""
import csv
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict, Counter
from statistics import median, mean
out=Path(__file__).resolve().parent
def read(n):
 with open(out/(n+'.csv'),encoding='utf-8-sig') as h:return list(csv.DictReader(h))
def save(f,rows):
 with open(out/(f+'.csv'),'w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader()
  for row in rows:w.writerow({k:f'{float(v):.6f}' if isinstance(v,F) else v for k,v in row.items()})
log=[]
def report(*s):log.append(' '.join(map(str,s)))
mods=['FLAIR','T1','T1ce','T2'];regs=['WT','TC','ET']
def pk(r):return r['source'],r['BraTS'],r['configuration']
def mask(r):return int(''.join(r[m] for m in mods),2)
G=defaultdict(dict)
for r in read('subsets'):
 f=G[pk(r)];m=mask(r);assert m not in f
 f[m]={z:F(r[z]) for z in regs}
assert all(sorted(f)==list(range(1,16)) for f in G.values())
def eq(x,y):assert abs(x-F(y))<=F('0.0005'),(x,y)
def diffs(v,bit):return {m:v[m|bit]-v[m] for m in range(1,16) if not m&bit}
main={pk(r) for r in read('profiles') if r['stratum']=='main'}
rank=Counter()
for r in read('summary'):
 k=pk(r);z=r['region'];v={m:s[z] for m,s in G[k].items()}
 eq(mean(v.values()),r['mean15']);eq(mean(v[i] for i in range(1,15)),r['mean14'])
 for i,mod in enumerate(mods):
  bit=8>>i;d=diffs(v,bit)
  eq(d[15-bit],r['drop_'+mod]);eq(mean(d.values()),r['marginal_'+mod])
  if k in main:
   for c in ('drop','marginal'):
    if F(r[c+'_'+mod])==max(F(r[c+'_'+a]) for a in mods):rank[z,c,mod]+=1
report('Grids',len(G),'main',len(main),'leaders',rank)
assert len(read('summary'))==3*len(G)
n=0
for r,a in zip(read('ablations'),read('ablation_changes'),strict=True):
 for j in regs+['overall']:
  if r['ref_'+j]:
   eq(F(r['new_'+j])-F(r['ref_'+j]),a[j]);n+=1
report('contrast rows',len(read('ablations')),'populated deltas',n)
index=read('pair_index')
def key(r):return r['source'],r['BraTS'],r['reference'],r['variant']
def calc(r,z='ET',bit=2):
 src,y,a,b=key(r);x=G[src,y,a];v=G[src,y,b]
 w={m:v[m][z]-x[m][z] for m in x}
 reductions={i:-d for i,d in diffs(w,bit).items()}
 full=reductions[15-bit];avg=mean(reductions.values())
 other=mean(u for i,u in reductions.items() if i!=15-bit)
 count=mean(mean(u for i,u in reductions.items() if bin(i).count('1')==j) for j in (1,2,3))
 md=median(reductions.values())
 return dict(source=src,year=y,reference=a,variant=b,mean15=mean(w.values()),wins=sum(i>0 for i in w.values()),full=full,seven=avg,six=other,by_count=count,median7=md,reverse7=int(full*avg<0),reverse6=int(full*other<0),reverse_count=int(full*count<0),reverse_median=int(full*md<0),contexts_opposite=sum(u*full<0 for u in reductions.values()),n_positive=sum(u>0 for u in reductions.values()),n_negative=sum(u<0 for u in reductions.values()))
for r in read('all_interactions'):
 c=calc(r,r['region'],8>>mods.index(r['sequence']))
 eq(c['full'],r['penalty_reduction_full']);eq(c['seven'],r['penalty_reduction_mean'])
 assert int(r['sign_change'])==c['reverse7']
report('interactions across sequences and regions',len(read('all_interactions')))
pairs=[calc(r) for r in index];save('paired_stress_test',pairs)
def summary(label,rows):
 perfect=[c for c in rows if c['wins']==15]
 return dict(scope=label,n=len(rows),papers=len({r['source'] for r in rows}),reversals=sum(r['reverse7'] for r in rows),improve_all=len(perfect),improve_all_but_penalty_grows=sum(r['full']<0 for r in perfect),both_signs=sum(bool(r['n_positive'] and r['n_negative']) for r in rows),six=sum(r['reverse6'] for r in rows),size_balanced=sum(r['reverse_count'] for r in rows),median=sum(r['reverse_median'] for r in rows),opposite_majority=sum(r['contexts_opposite']>=4 for r in rows))
names=list(dict.fromkeys(r['source'] for r in pairs))
sets=[summary('all',pairs)]
for name in names:sets.append(summary(name,[r for r in pairs if r['source']==name]))
for name in names:sets.append(summary('drop '+name,[r for r in pairs if r['source']!=name]))
for name,fn in [('without three Qiu reports',lambda r:r['source'] not in ('gg','pndc','mavp')),('mmFormer and M2FTrans only',lambda r:r['reference'].startswith(('mmFormer','M2FTrans'))),('both above 0.25',lambda r:min(abs(r['full']),abs(r['seven']))>F('0.25')),('both above 0.50',lambda r:min(abs(r['full']),abs(r['seven']))>F('0.50')),('both above 1',lambda r:min(abs(r['full']),abs(r['seven']))>1),('without inferred year',lambda r:(r['source'],r['year'])!=('mg','2020'))]:
 sets.append(summary(name,[r for r in pairs if fn(r)]))
report('unweighted report average of sign reversal proportions',float(mean(F(r['reversals'],r['n']) for r in sets[1:9])))
add=[calc(dict(r,BraTS='2015')) for r in index if r['source']=='gg' and r['BraTS']=='2018']
save('GSS_2015_effects',add);sets.append(summary('exploratory plus GSS 2015',pairs+add))
save('sensitivity_by_report',sets)
for f in ['sources','candidate_screen','collection_screen']:
 k='role' if f=='sources' else 'decision';report(f,Counter(r[k] for r in read(f)))
report('same stated reason count',Counter(r['reason'] for r in read('candidate_screen')).most_common(1))
report('year 2026',Counter(r['role'] for r in read('sources')if r['year']=='2026'))
report('identical controls or very close at displayed precision')
for i,r in enumerate(index):
 x=G[key(r)[:3]]
 for q in index[:i]:
  y=G[key(q)[:3]]
  matches=[sum(x[m][z]==y[m][z] for m in x)for z in regs]
  if max(matches)>=13:report(key(r)[:3],key(q)[:3],matches)
for item in log:print(item)

# Selection sensitivity. Preserve the existing profiles and add the endpoint from each paired comparison on the same three main editions.
endpoints={(r['source'],r['BraTS'],r['variant']) for r in index if r['BraTS'] in ('2018','2020','2023')}
assert len(main|endpoints)==62
trail=[]
for label,keep in [('main',main),('also include paired intervention endpoints',main|endpoints)]:
 for z in regs:
  for metric in ['drop','marginal']:
   rows=[r for r in read('summary') if pk(r) in keep and r['region']==z]
   target='FLAIR' if z=='WT' else 'T1ce'
   exceptions=[r for r in rows if F(r[metric+'_'+target])<max(F(r[metric+'_'+q]) for q in mods)]
   trail.append(dict(scope=label,region=z,metric=metric,sequence=target,n=len(rows),top_or_tied=len(rows)-len(exceptions),exceptions=' | '.join(' '.join(pk(r)) for r in exceptions)))
save('regional_stress_test',trail)
def linkage(r):
 a=r['reference'].replace(' control','');b=r['variant'].replace(' + GSS',' GSS')
 return (r['source'],r['BraTS'],a,b)
aggs={key(r):r for r in read('ablations')}
rows=[]
for r in index:
 s,y,a,b=key(r); ar=aggs[linkage(r)]
 for name,side in [(a,'ref'),(b,'new')]:
  xs=G[s,y,name]
  for z in regs:
   ag=ar[side+'_'+z]
   d=mean(x[z] for x in xs.values())-F(ag)
   rows.append(dict(source=s,year=y,configuration=name,region=z,table=ar['table'],aggregate_in_ablations=ag,mean_of_cells=mean(x[z] for x in xs.values()),delta=d,over_0_01=int(abs(d)>F('0.01')),origin='recomputed' if s=='corr' else 'source aggregate'))
save('paired_mean_audit',rows)
for z in ('ET','any'):
 flags={(u['source'],u['year'],u['configuration']) for u in rows if u['origin']=='source aggregate' and u['over_0_01'] and z in (u['region'],'any')}
 subset=[r for r in pairs if not any((r['source'],r['year'],r[arm]) in flags for arm in ['reference','variant'])]
 sets.append(summary('drop '+z+' mean flags',subset))
save('sensitivity_by_report',sets)
