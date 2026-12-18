from pathlib import Path
import csv,collections
from decimal import Decimal as F
p=Path(__file__).parent
def read(n):return list(csv.DictReader((p/(n+'.csv')).open()))
def out(n,r):
 with (p/(n+'.csv')).open('w',newline='') as h:
  w=csv.writer(h);w.writerows(r)
pairs=read('expanded_results')
ctx=read('A_per_context')[:53]
grids=collections.defaultdict(dict)
for x in read('expanded_cells_ET'):
 grids[x['pair']][x['FNCT']]=(F(x['base_ET']),F(x['variant_ET']))
summ=[['scenario','reports','pairs','opposite','wins','events','increases_gt_1','mixed_context_signs','mean_gain_positive','ids']]
tags=collections.Counter()
for row,a in zip(pairs,ctx):
 assert row['pair']==a['pair']
 g=grids[row['pair']];row['ends']=[tuple(g[m][i] for m in sorted(g)) for i in [0,1]];tags.update(row['ends'])
 row['mean']=sum(v-u for u,v in g.values())/15
 row['a']=[F(a[k]) for k in a if k.startswith('A_')]
 row['flag']=a['flagged']
def report(title,r):
 summ.append([title,len({x['source'] for x in r}),len(r),sum(int(x['opposite']) for x in r),sum(int(x['all_gain']) for x in r),sum(int(x['event']) for x in r),sum(x['event']=='1' and F(x['increase'])>1 for x in r),sum(min(x['a'])<0<max(x['a']) for x in r),sum(x['mean']>0 for x in r),' '.join(x['pair'] for x in r)])
report('all',pairs)
for t in ('0.25','0.50','1.00'):
 report('both greater than '+t,[x for x in pairs if min(abs(F(x['increase'])),abs(F(x['mean_increase'])))>F(t)])
report('all arms unique',[x for x in pairs if all(tags[c]==1 for c in x['ends'])])
report('named mmFormer and M2FTrans',[x for x in pairs if x['reference'].replace(' control','') in ('mmFormer','M2FTrans')])
report('RFNet',[x for x in pairs if x['reference'].replace(' control','')=='RFNet'])
report('no flagged means',[x for x in pairs if x['flag']=='0'])
report('remove same ET baseline and flagged means',[x for x in pairs if x['flag']=='0' and tags[x['ends'][0]]==1])
out('robustness',summ)
stats=[['pair','source','reference','variant','mean_gain','ET_reference_repeated','ET_variant_repeated','source_edition']]
for x in pairs:stats.append([x['pair'],x['source'],x['reference'],x['variant'],round(x['mean'],6),*[int(tags[c]>1) for c in x['ends']],x['year']])
out('summary_per_pair',stats)
