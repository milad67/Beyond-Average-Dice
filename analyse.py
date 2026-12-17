"""Recompute descriptive contrasts from published aggregates. Python 3.10+ standard library."""
from csv import DictReader,writer
from pathlib import Path
from statistics import mean
from decimal import Decimal as D, ROUND_HALF_UP
from itertools import product
from collections import defaultdict
import os
os.chdir(Path(__file__).resolve().parent)
def read(file):
 with open(file+'.csv',encoding='utf-8-sig') as f:return list(DictReader(f))
def write(file,fields,rows):
 with open(file+'.csv','w',encoding='utf-8',newline='') as f:
  w=writer(f);w.writerow(fields.split());w.writerows(rows)
def fmt(x):return str(x.quantize(D('0.001'),rounding=ROUND_HALF_UP))
def mask(r):return ''.join(r[x] for x in mod)
mod=['FLAIR','T1','T1ce','T2']
regs=['WT','TC','ET']
allm=sorted(''.join(i) for i in product('01',repeat=4) if '1' in i)
def load(file):
 data=defaultdict(dict)
 for r in read(file):
  k=r['source'],r['BraTS'],r['configuration']
  v=mask(r);assert v not in data[k] and v in allm
  data[k][v]=list(map(D,(r[z] for z in regs)))
  assert all(0<=a<=100 for a in data[k][v])
 for v in data.values():assert sorted(v)==allm
 return data
data=load('subsets')
def without(s,i):return s[:i]+'0'+s[i+1:]
def include(i):return [s for s in allm if s[i]=='1' and s.count('1')>1]
def groups(v):
 return [v['1111'],mean(v.values()),mean(v[s] for s in allm if s!='1111'),*[mean(v[s] for s in allm if s.count('1')==i) for i in range(1,4)],min(v.values()),*[v['1111']-v[without('1111',i)] for i in range(4)],*[mean(v[s]-v[without(s,i)] for s in include(i)) for i in range(4)]]
header='source BraTS configuration region full mean15 mean14 one two three minimum drop_FLAIR drop_T1 drop_T1ce drop_T2 marginal_FLAIR marginal_T1 marginal_T1ce marginal_T2'
def vector(x,j):return {s:y[j] for s,y in x.items()}
write('summary',header,([*k,z,*map(fmt,groups(vector(a,j)))] for k,a in data.items() for j,z in enumerate(regs)))
write('matched_contexts','source BraTS configuration region sequence without_mask with_mask gain',([*k,z,m,without(s,i),s,fmt(a[s][j]-a[without(s,i)][j])] for k,a in data.items() for j,z in enumerate(regs) for i,m in enumerate(mod) for s in include(i)))
pairs=[]
for rr in read('pair_index'):
 src,y,base,new=[rr[f] for f in ('source','BraTS','reference','variant')]
 for j,z in enumerate(regs):
  a=vector(data[src,y,base],j);b=vector(data[src,y,new],j)
  diff={s:b[s]-a[s] for s in allm}
  missing=mean(diff[s] for s in allm if s[2]=='0')
  present=mean(diff[s] for s in allm if s[2]=='1' and s!='0010')
  pairs.append([src,y,base,new,z,*map(fmt,[mean(diff.values()),diff['1111'],diff['1101'],diff['1101']-diff['1111'],missing,present,missing-present]),sum(x>0 for x in diff.values()),sum(x<0 for x in diff.values())])
write('paired','source BraTS reference variant region mean15 full no_T1ce attenuation_full mean7_absent mean7_present attenuation7 positives negatives',pairs)
bd=load('boundaries')
write('boundary_summary','source BraTS configuration region metric full no_T1ce no_FLAIR mean15',([*k,z,'bAHD_mm' if k[0]=='dist' else 'HD95_mm',*map(fmt,[a['1111'][j],a['1101'][j],a['0111'][j],mean(vector(a,j).values())])] for k,a in bd.items() for j,z in enumerate(regs)))
post=read('postprocessing')
for r in post:assert D(r['after_ET'])==data['un',r['BraTS'],'UniME'][mask(r)][2]
for y in ('2023','2024'):
 rows=[r for r in post if r['BraTS']==y];assert sorted(mask(r) for r in rows)==allm
 print(y,'postprocessing, mean ET change',fmt(mean(D(r['after_ET'])-D(r['before_ET']) for r in rows)))
print(len(data),'complete grids,',len(data)*45,'Dice cells,',len(bd)*45,'boundary cells')
if Path('ablations.csv').exists():
 ab=read('ablations');out=[]
 for r in ab:
  delta=[fmt(D(r['new_'+z])-D(r['ref_'+z])) if r['ref_'+z] else '' for z in regs+['overall']]
  assert any(delta)
  out.append([r[x] for x in ['source','table','BraTS','scope','reference','variant','metric']]+delta)
 write('ablation_changes','source table BraTS scope reference variant metric WT TC ET overall',out)
 print(len(ab),'contrast rows across',len(set(r['source'].replace('emapp','emrm').replace('ua','un') for r in ab)),'reports')

# A profile is a configuration on one edition, not an independent experiment.
def stratum(k):
 src,y,name=k
 if src=='u031':return 'architecture sensitivity'
 if src=='u041':return 'author version'
 if y=='2021':return '2021 extension'
 if y=='2015':return 'historical'
 if src in ['gg','pndc','passion','mavp','corr','few','mg'] or name=='GFF':return 'paired control series'
 if y=='2019':return '2019 extension'
 if y=='2024':return 'post-treatment'
 if src in ['mask','am','mem','d3']:return 'preprint'
 return 'main'
main=sorted((k for k in data if stratum(k)=='main'),key=lambda k:(k[1],k[2].lower()))
def parent(src):return {'emapp':'emrm','ua':'un'}.get(src,src)
profiles=[]
for k in sorted(data):
 for j,z in enumerate(regs):
  g=groups(vector(data[k],j))
  rank=lambda a:'+'.join(m for m,v in zip(mod,a) if v==max(a))
  profiles.append([*k,z,stratum(k),rank(g[7:11]),rank(g[11:]),*map(fmt,[g[9],g[13],g[13]-g[9],g[7]])])
write('profiles','source BraTS configuration region stratum largest_drop largest_marginal drop_T1ce marginal_T1ce extra_T1ce drop_FLAIR',profiles)
for ss in (['main'],['main','preprint']):
 subset=[r for r in profiles if r[4] in ss]
 print(ss,len({parent(r[0]) for r in subset}),'reports')
 for z,m in zip(regs,['FLAIR','T1ce','T1ce']):
  rows=[r for r in subset if r[3]==z]
  print(z,len(rows),'largest drop',m,sum(r[5]==m for r in rows),'largest marginal',sum(r[6]==m for r in rows))
  if z=='ET':print('additional penalty range',min(D(r[9]) for r in rows),max(D(r[9]) for r in rows))
detail=[]
for r in pairs:
 if r[4]!='ET':continue
 src,y,base,new=r[:4]
 a=data[src,y,base];b=data[src,y,new]
 for t in include(2):
  s=without(t,2);u=b[s][2]-a[s][2];v=b[t][2]-a[t][2]
  detail.append([src,y,base,new,s,t,*map(fmt,[u,v,u-v])])
write('interaction','source BraTS reference variant without_mask with_mask gain_without gain_with attenuation',detail)
checks=[('malc','2019','MALCNet','1','63.60'),('malc','2020','MALCNet','2','64.10'),('gg','2020','RFNet + GSS','8','66.42'),('ls','2020','LS3M','1','63.60'),('kd','2024','MST-KDNet','1','59.8'),('sfu','2020','GFF','2','55.31'),('sfu','2020','SFusion','2','57.32')]
write('mean_checks','source BraTS configuration table printed_ET computed_ET computed_minus_printed',([*r,fmt(x),fmt(x-D(r[-1]))] for r in checks for x in [mean(vector(data[tuple(r[:3])],2).values())]))
assert len({parent(k[0]) for k in data})==45 and len(main)==38
assert {parent(k[0]) for k in data} <= {parent(r['source']) for r in read('all_reports')}
for r in ab:
 for z in regs+['overall']:assert bool(r['ref_'+z])==bool(r['new_'+z])
assert len(detail)==182

focused=[k for k in main if k[0] in ('mm','cma','tm','mfc','sfu','rem','mmc','mti','pd','m2','malc','u064','u079')]
write('focus','source BraTS configuration ET_full ET_no_T1ce penalty contribution extra',([*k,*map(fmt,[g[0],g[0]-g[9],g[9],g[13],g[13]-g[9]])] for k in focused for g in [groups(vector(data[k],2))]))
training=[[r['scope'],r['reference'],r['ref_ET'],r['new_ET'],fmt(D(r['new_ET'])-D(r['ref_ET']))] for r in ab if r['source']=='kmd' and r['table']=='2']
assert len(set(tuple(r[:2]) for r in training))==18
write('training','missing_rates_T1_and_T1ce_FLAIR_T2 model baseline_ET with_KMD_ET change_ET',training)
# Repeated reported vectors need not imply the same underlying patients.
seen=defaultdict(list)
for k,prof in data.items():
 for j,reg in enumerate(regs):
  seen[reg,tuple(prof[m][j] for m in allm)].append(k)
write('identical','region source1 edition1 model1 source2 edition2 model2',([rg,*ks[u],*ks[v]]for (rg,_),ks in seen.items() for u in range(len(ks)) for v in range(u+1,len(ks))))
def direction(x):
 return 1 if x>0 else -1 if x<0 else 0
results=[]
for rr in read('pair_index'):
 src,y,a,b,h=rr.values()
 for j,reg in enumerate(regs):
  for i,sq in enumerate(mod):
   scores=[groups(vector(data[src,y,m],j))for m in (a,b)]
   x,z=scores
   full=x[7+i]-z[7+i];avg=x[11+i]-z[11+i]
   results.append([src,y,a,b,h,reg,sq,*map(fmt,[z[1]-x[1],z[0]-x[0],z[0]-z[7+i]-x[0]+x[7+i],full,avg]),int(direction(full)*direction(avg)<0)])
write('all_interactions','source BraTS reference variant intervention region sequence mean_gain full_gain absent_gain penalty_reduction_full penalty_reduction_mean sign_change',results)
for reg in regs:
 print(reg,'sign changes by sequence', [sum(q[-1] for q in results if q[5:7]==[reg,m]) for m in mod])
# Sensitivity checks for ET / T1ce. One extra digit cannot remove published rounding.
target=[r for r in results if r[5:7]==['ET','T1ce']]
summary=[]
for label,keep in [('all',lambda r:True),('without_inferred_edition',lambda r:r[:2]!=['mg','2020']),('without_PNDC',lambda r:r[0]!='pndc'),('transformer_backbones',lambda r:r[2] in ('mmFormer','mmFormer control','M2FTrans')),('one_per_identical_ET_control',lambda r:True),('both_abs_above_0.25',lambda r:min(abs(D(r[10])),abs(D(r[11])))>D('0.25'))]:
 profiles_seen=set();sel=[]
 for r in target:
  if not keep(r):continue
  signature=tuple(data[tuple(r[:3])][m][2] for m in allm)
  if label.startswith('one_per') and signature in profiles_seen:continue
  profiles_seen.add(signature)
  sel.append(r)
 summary.append([label,len(sel),len(set(r[0] for r in sel)),sum(r[-1] for r in sel),sum(D(r[10])<0 for r in sel),sum(D(r[11])<0 for r in sel)])
write('sensitivity','rule comparisons reports sign_changes penalty_grows_full penalty_grows_mean',summary)
assert len(results)==312 and len(data)==112
# The CCSD path experiment omits T2 throughout. Treat its three matched contexts separately.
partial=defaultdict(dict)
for r in read('ccsd_partial'):
 partial[r['path']][mask(r)]=[D(r[z]) for z in regs]
for a in partial.values():
 assert set(a)=={s for s in allm if s[-1]=='0'}
 for v in a:assert partial['Default'][v]==data['ccsd','2018','CCSD'][v]
cc=[]
for path in ('Random','Min-C'):
 for m in ['1000','0100','1100']:
  t=m[:2]+'10'
  for j,reg in enumerate(regs):
   x=partial['Default'][m][j]-partial[path][m][j]
   y=partial['Default'][t][j]-partial[path][t][j]
   cc.append([path,m,t,reg,x,y,x-y])
write('ccsd_interaction','reference without_mask with_mask region gain_without gain_with reduction',cc)
for y in ['2018','2020']:
 v=vector(data['pd',y,'PDFormer'],2)
 print('PDFormer',y,*[fmt(mean(x for s,x in v.items() if s[2]==m)) for m in '01'])
for j in range(3):
 g=[groups(vector(data[k],j)) for k in main];i=[7,9,9][j]
 print(regs[j],min(x[i]for x in g),max(x[i]for x in g))
checks2=[('m2','2020','M2FTrans','II','WT','87.86'),('ccsd','2018','CCSD','1','WT','86.47'),('ccsd','2018','CCSD','3','WT','86.44'),('mti','2018','MTI','IV','TC','77.90'),('mmc','2018','MMCFormer','1','WT','85.9')]
write('regional_checks','source BraTS configuration table region printed computed15 delta',([*r,fmt(x),fmt(x-D(r[-1]))]for r in checks2 for x in [mean(vector(data[tuple(r[:3])],regs.index(r[-2])).values())]))
# The 2 x 2 comparison stays separate from the full-intervention index.
factor=[]
for reg,j in zip(regs,range(3)):
 for m in allm:
  a,b,c,d=[data['mg','2020',name][m][j] for name in ['Base','CR','Meta-AMF','Base + MGML']]
  factor.append([reg,m,a,b,c,d,c-a,d-b,d-b-c+a])
write('mg_components','region mask baseline CR MetaAMF both gain_without_CR gain_with_CR interaction',factor)

import stress
import quality
import report_bootstrap; report_bootstrap.run()

import extension; extension.run()
import fulltext
