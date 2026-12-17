"""Recalculate the separate December follow-up. All inputs are Dice percentages."""
import csv
from pathlib import Path
from statistics import mean
root=Path(__file__).resolve().parent
def read(name):
 with (root/(name+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def run():
 rows=read('additional_inputs')
 scopes={'ReHyDIL':(87.78,79.49,66.16),'FedAvg':(58.09,),'FedAMM':(69.71,)}
 assert len(rows)==len(set((r['model'],r['mask']) for r in rows))==58
 with (root/'additional_checks.csv').open('w',newline='') as f:
  w=csv.writer(f)
  w.writerow(['model','metric','sets','printed_mean','cell_mean','T1ce_penalty_at_largest_set','mean_T1ce_contribution','contexts'])
  for model in dict.fromkeys(r['model'] for r in rows):
   for j,metric in enumerate(['WT','TC','ET'] if model=='ReHyDIL' else ['source_Dice']):
    g={int(r['mask'],2):float(r[metric]) for r in rows if r['model']==model}
    assert all(0<=x<=100 for x in g.values())
    if model in scopes:assert set(g)==set(range(1,16))
    m=max(g)
    ds=[g[k|2]-g[k] for k in g if not k&2 and k|2 in g]
    w.writerow([model,metric,len(g),scopes[model][j] if model in scopes else '',round(mean(g.values()),5) if len(g)==15 else '',round(g[m]-g[m-2],3),round(mean(ds),5) if len(ds)==7 else '',len(ds)])
 assert len(read('additional_ablations'))==15
 assert sum(i['use']=='full text unavailable' for i in read('update_screen'))==13
if __name__=='__main__':run()
