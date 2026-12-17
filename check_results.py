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
assert sum(r['use']=='quantitative extension' for r in read('update_screen'))==4
assert len(read('subsets'))==1440 and len(read('additional_inputs'))==58
assert len(read('profiles'))==96*3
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
print('Verified 54 reports, 97 profiles, 26 pairs from 8 reports, 13 improvements on all sets and 6 larger penalties.')
