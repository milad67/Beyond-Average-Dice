"""Exact enumeration of the empirical report bootstrap, with eight source clusters."""
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial,prod
import csv
def run():
 base=Path(__file__).parent
 groups=defaultdict(list)
 with (base/'paired_stress_test.csv').open() as h:
  for r in csv.DictReader(h): groups[r['source']].append(r)
 n=len(groups); assert n==8
 result=[]
 for name,fn in [('reversal',lambda r:int(r['reverse7'])),('all_gains_and_increased_loss',lambda r:int(r['wins']=='15' and F(r['full'])<0)),('all_gains',lambda r:int(r['wins']=='15'))]:
  rates=[F(sum(map(fn,rs)),len(rs)) for rs in groups.values()]
  weights=Counter()
  for a in combinations_with_replacement(range(n),n):
   weights[sum(rates[i] for i in a)/n]+=factorial(n)//prod(factorial(x) for x in Counter(a).values())
  assert sum(weights.values())==n**n
  def quantile(p):
   count=0
   for x,y in sorted(weights.items()):
    count+=y
    if count>=n**n*p:return float(x)
  result.append([name,n,n**n,float(sum(rates)/n),quantile(F(1,40)),quantile(F(39,40))])
 with (base/'report_bootstrap.csv').open('w',newline='') as h:
  w=csv.writer(h);w.writerow(['outcome','reports','ordered_draws','equal_report_fraction','p025','p975']);w.writerows(result)
if __name__=='__main__':run()
