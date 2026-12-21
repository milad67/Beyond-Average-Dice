"""Secondary outcomes in the manuscript sign convention."""
from fractions import Fraction as Q
import csv,statistics as st,collections as c
from pathlib import Path
D=Path(__file__).parent
def read(k):return list(csv.DictReader((D/(k+'.csv')).open()))
def out(k,a):
 with (D/(k+'.csv')).open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(a[0]));w.writeheader();w.writerows(a)
flag={(x['source'],x['year'],x['configuration']) for x in read('paired_mean_audit') if x['over_0_01']=='1'}
flag.update((x['record'],x['edition'],x['arm']) for x in read('new_means') if x['beyond']=='1')
cells=c.defaultdict(dict)
for x in read('all_printed_cells_ET'):cells[int(x['pair'])][int(x['FNCT'],2)]=Q(x['variant_ET'])-Q(x['base_ET'])
v=[];tab=[];s=[]
for i,x in enumerate(read('all_printed_results'),1):
 g=cells[i]; a={m:g[m]-g[m+2] for m in [1,4,8,5,9,12,13]}
 f=a[13];u=st.mean(a.values())
 assert -f==Q(x['increase']) and abs(float(u)+float(x['mean_increase']))<1e-6
 vals=dict(full=f,seven=u,six=st.mean(list(a.values())[:-1]),by_count=st.mean([st.mean(y for m,y in a.items() if bin(m).count('1')==j) for j in (1,2,3)]),median7=st.median(a.values()))
 r=dict(pair=i,source=x['source'],all_gain=int(x['all_gain']),event=int(x['event']),flagged=int(any((x['source'],x['year'],x[k]) in flag for k in ['reference','variant'])),**vals)
 v.append(r)
 tab.append({**r,**{'A_'+format(m,'04b'):y for m,y in a.items()}})
for scope in [26,40,48,54,61]:
 b=v[:scope]
 def record(label,rows):
  a=dict(scope=scope,analysis=label,pairs=len(rows),reports=len(set(x['source'] for x in rows)),wins=sum(x['all_gain'] for x in rows),events=sum(x['event'] for x in rows))
  for k in ['seven','six','by_count','median7']:
   a['opposite_'+k]=sum(x['full']*x[k]<0 for x in rows)
  for t in ['0.25','0.50','1.00']:
   a['eligible_above_'+t]=sum(min(abs(x['full']),abs(x['seven']))>Q(t) for x in rows)
   a['both_above_'+t]=sum(x['full']*x['seven']<0 and min(abs(x['full']),abs(x['seven']))>Q(t) for x in rows)
  a['report_mean_opposite']=round(st.mean(st.mean(y['full']*y['seven']<0 for y in rows if y['source']==j) for j in sorted(set(x['source'] for x in rows))),7)
  s.append(a)
 record('no flagged means', [x for x in b if not x['flagged']])
 record('without inferred MGML',[x for x in b if x['pair']!=23])
 record('without GSS PNDC MAVP',[x for x in b if x['source'] not in ('gg','pndc','mavp')])
 record('without GSS PNDC MAVP CMR-PCL',[x for x in b if x['source'] not in ('gg','pndc','mavp','S104')])
 record('without all five linked reports',[x for x in b if x['source'] not in ('gg','pndc','mavp','S104','S161')])
 record('without S060 S105',[x for x in b if x['source'] not in ('S060','S105')])
 for r in read('cluster_check'):
  if int(r['scope'])==scope:record(r['rule'],[x for x in b if str(x['pair']) not in r['removed'].split()])
 for j in sorted(set(x['source'] for x in b)):record('omit '+j,[x for x in b if x['source']!=j])
out('A_per_context',[{k:round(float(y),7) if isinstance(y,Q) else y for k,y in r.items()} for r in tab])
out('A_sensitivity',s)
