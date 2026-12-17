"""Check the principal denominators and ET result after running analyse.py."""
import csv
from pathlib import Path
from decimal import Decimal
def read(name):
 with Path(__file__).with_name(name+'.csv').open(encoding='utf-8-sig') as f:
  return list(csv.DictReader(f))
assert len(read('report_map'))==50
assert len(read('update_screen'))==81
assert len({r['doi'].lower() for r in read('update_screen')})==81
assert sum(r['use']=='quantitative extension' for r in read('update_screen'))==16
assert len(read('subsets'))==1680 and len(read('additional_inputs'))==58
assert len(read('profiles'))==112*3
assert len({r['comparison'] for r in read('contrast_quality')})==223
assert len(read('protocol_review'))==68
rows=[r for r in read('paired') if r['region']=='ET']
assert len(rows)==26 and len({r['source'] for r in rows})==8
all_up=[r for r in rows if int(r['positives'])==15]
assert len(all_up)==13
assert sum(Decimal(r['attenuation_full'])<0 for r in all_up)==6
observed=[r for r in read('paired_mean_audit') if r['origin']=='source aggregate']
assert len(observed)==144 and sum(int(r['over_0_01']) for r in observed)==13
assert all(abs(float(r['cell_mean'])-float(r['printed_mean']))<=0.01 for r in read('additional_checks') if r['printed_mean'])
assert len(read('all_reports'))==len({r['source'] for r in read('all_reports')})==66
assert len(read('ft_ablation_arms'))==97
assert len(read('ft_mean_checks'))==45
assert sum(int(r['exceeds_bound']) for r in read('ft_mean_checks'))==6
assert len(read('matched_contexts'))==112*3*4*7
main=[r for r in read('profiles') if r['region']=='ET' and r['stratum']=='main']
assert len(main)==38 and sum(Decimal(r['extra_T1ce'])>0 for r in main)==36
assert len(read('ft_paired_contexts'))==42
assert all(r['use']!='full text unavailable' for r in read('update_screen'))
print('Verified 66 reports, 112 profiles, 38 main profiles, 26 pairs from 8 reports, 13 improvements on all sets and 6 larger penalties.')
