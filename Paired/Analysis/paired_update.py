"""Run with Python 3.10+ using only the standard library. The source inputs are frozen v7.1 tables."""
from pathlib import Path
from collections import defaultdict, Counter
from decimal import Decimal as F
from fractions import Fraction as Q
import csv,statistics as st,itertools as it,math,re
D=Path(__file__).resolve().parent
def read(t):return list(csv.DictReader((D/(t+'.csv')).open()))
def write(t,a):
 with (D/(t+'.csv')).open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(a[0]));w.writeheader();w.writerows(a)
def fmt(x):return round(float(x),7)
z=defaultdict(dict)
for r in read('subsets'):
 key=r['source'],r['BraTS'],r['configuration']
 m=int(''.join(r[t] for t in ('FLAIR','T1','T1ce','T2')),2)
 assert m not in z[key]
 z[key][m]=tuple(F(r[x]) for x in ('WT','TC','ET'))
A=[];vectors=[];data=[];ctx=[]
for i,row in enumerate(read('pair_index'),1):
 s,y,u,v=(row[t] for t in ('source','BraTS','reference','variant'))
 b,a=[z[s,y,n] for n in [u,v]]
 assert set(b)==set(a)==set(range(1,16))
 vectors.append(tuple(b[k] for k in range(1,16)))
 for k in range(1,16):
  data.append(dict(pair=i,source=s,edition=y,FNCT=f'{k:04b}',base_ET=b[k][2],variant_ET=a[k][2]))
 for j,region in enumerate(['WT','TC','ET']):
  def gain(k):return a[k][j]-b[k][j]
  for bit,mod in [(8,'FLAIR'),(4,'T1'),(2,'T1ce'),(1,'T2')]:
   subsets=[k for k in range(1,16) if not k&bit]
   inc=[gain(k|bit)-gain(k) for k in subsets]
   assert len(inc)==7 and inc[-1]==gain(15)-gain(15-bit)
   wins=min(gain(k) for k in range(1,16))>0
   ctx.append(dict(pair=i,source=s,region=region,sequence=mod,all_gain=int(wins),increase=inc[-1],mean_increase=fmt(sum(inc)/7),full_event=int(wins and inc[-1]>0),seven_event=int(wins and sum(inc)>0)))
   if region!='ET' or bit!=2:continue
   g=[gain(k) for k in range(1,16)]
   # Worst-case per-score rounding error for decimal places retained in the data file.
   def bound(k):return sum(F(10)**q[k][j].as_tuple().exponent for q in (a,b))/2
   certain=min(gain(k)-bound(k) for k in range(1,16))>0
   A.append(dict(pair=i,source=s,year=y,reference=u,variant=v,baseline_all=b[15][2],modified_all=a[15][2],baseline_noC=b[13][2],modified_noC=a[13][2],gain_all=gain(15),gain_noC=gain(13),min_gain=min(g),wins=sum(x>0 for x in g),all_gain=int(wins),increase=inc[-1],event=int(wins and inc[-1]>0),mean_increase=fmt(sum(inc)/7),opposite=int(sum(inc)*inc[-1]<0),certain_win=int(certain),certain_event=int(certain and inc[-1]>bound(13)+bound(15))))
orig=read('paired_stress_test')
assert len(A)>=len(orig)==26
for x,r in zip(A,orig):
 assert (x['source'],x['year'],x['reference'],x['variant'])==tuple(r[k] for k in ('source','year','reference','variant'))
 assert int(r['wins'])==x['wins'] and int(r['reverse7'])==x['opposite']
 assert F(r['full'])==-x['increase'] and abs(float(r['seven'])+x['mean_increase'])<1e-6
write('cells_ET',data);write('results',A);write('regions',ctx)
sources=sorted(set(x['source'] for x in A))
def count(rows):return len(rows),sum(x['all_gain'] for x in rows),sum(x['event'] for x in rows)
def grouped(rows):return [count([x for x in rows if x['source']==s]) for s in sorted(set(x['source'] for x in rows))]
def grouped_ratio(t):
 a=[Q(e,w) for n,w,e in t if w]
 return st.mean(a) if a else None
def stat(k,b):
 n,w,e=count(b);t=grouped(b);f=grouped_ratio(t)
 return dict(scenario=k,pairs=n,reports=len(t),wins=w,events=e,reports_with_wins=sum(w1>0 for _,w1,_ in t),reports_with_event=sum(e1>0 for _,_,e1 in t),conditional=fmt(Q(e,w)) if w else '',macro_conditional=fmt(f) if f is not None else '',ratio_of_report_means=fmt(sum(Q(e,n) for n,w,e in t)/sum(Q(w,n) for n,w,e in t)) if w else '',macro_joint=fmt(st.mean(Q(e,n) for n,w,e in t)),opposite=sum(x['opposite'] for x in b),removed=' '.join(str(x['pair']) for x in A if x not in b) if k.startswith('drop') else '')
summ=[stat('all',A)]
by=[]
for s in sources:
 by.append(stat(s,[x for x in A if x['source']==s]))
 summ.append(stat('omit '+s,[x for x in A if x['source']!=s]))
write('by_report',by)
dups=[];filters=defaultdict(set)
for i,j in it.combinations(range(len(A)),2):
 a,b=vectors[i],vectors[j]
 diff=[abs(x[2]-y[2]) for x,y in zip(a,b)]
 def arch(k):return (A[k]['year'],A[k]['reference'].replace(' control','').lower())
 tests={'all_45':a==b,'ET_15':max(diff)==0,'ET_14_of_15':diff.count(0)>=14,'ET_within_0.10':max(diff)<=F('.10'),'ET_or_WT_and_TC':max(diff)==0 or all(x[:2]==y[:2] for x,y in zip(a,b)),'backbone_edition':arch(i)==arch(j),'backbone_any_edition':arch(i)[1]==arch(j)[1]}
 if any(tests.values()):
  dups.append(dict(first=i+1,second=j+1,identical_ET=diff.count(0),max_ET_gap=max(diff),**tests))
 for test,hit in tests.items():
  if hit:filters[test].update([i+1,j+1])
for k,ids in filters.items():summ.append(stat('drop '+k,[r for r in A if r['pair'] not in ids]))
for t in ['0.25','0.50','1.00']:
 b=[{**x,'event':int(x['all_gain'] and x['increase']>F(t))} for x in A]
 summ.append(stat('increase above '+t,b))
for name,fn in [('positive seven mean',lambda x:x['mean_increase']>0),('positive both',lambda x:x['mean_increase']>0 and x['increase']>0)]:
 summ.append(stat(name,[{**x,'event':int(x['all_gain'] and fn(x))} for x in A]))
summ.append(stat('stored precision',[{**x,'event':x['certain_event'],'all_gain':x['certain_win']} for x in A]))
write('overlap',dups);write('sensitivity',summ)
# Exact multinomial resampling by convolution of whole-report contributions.
t=grouped(A);n=len(t); boot=defaultdict(Counter)
def draws(k):
 v=Counter({(0,0):1});items=Counter(k)
 for step in range(n):
  b=Counter()
  for (x,y),m in v.items():
   for (u,r),w in items.items(): b[(x+u,y+r)]+=m*w
  v=b
 assert sum(v.values())==n**n
 return v
for name,rows in [('joint_mean',[(Q(e,k),1) for k,w,e in t]),('pooled_conditional',[(e,w) for k,w,e in t]),('macro_conditional',[(Q(e,w),1) if w else (0,0) for k,w,e in t]),('report_mean_opposite',[(Q(r['opposite'],r['pairs']),1) for r in by])]:
 for (num,den),freq in draws(rows).items():
  if den:boot[name][Q(num,den)]+=freq
def quant(d,p):
 z=0
 for v,c in sorted(d.items()):
  z+=c
  if z>=p*sum(d.values()):return fmt(v)
write('resampling',[dict(estimate=k,total=n**n,valid=sum(d.values()),undefined=n**n-sum(d.values()),p025=quant(d,Q(1,40)),p975=quant(d,Q(39,40))) for k,d in boot.items()])
assert sum(boot['joint_mean'].values())==n**n
