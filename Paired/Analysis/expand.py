"""Use the same estimator on prespecified inputs, with the original 26 kept as the first block."""
from pathlib import Path
import tempfile,shutil,csv,subprocess,sys,collections,itertools
D=Path(__file__).resolve().parent
def read(n):return list(csv.reader((D/(n+'.csv')).open()))
def write(f,rows):
 with f.open('w',newline='') as h:csv.writer(h).writerows(rows)
series=read('new_pairs')[1:];grids=read('new_profiles')[1:]
overall=[];cond=[]
for label,keep in [('expanded',lambda r:r[6]=='extension'),
 ('without_MMITS',lambda r:r[6]=='extension' and r[0]!='S031'),('v9_primary',lambda r:r[6]=='extension' and r[0] not in ('S083','S193','S031')),
 ('without_second_batch',lambda r:r[6]=='extension' and r[0] not in ('S031','S161','S144','S122','S083','S193')),
 ('incremental_GSS',lambda r:r[6]=='extension'),
 ('without_S161',lambda r:r[6]=='extension' and r[0]!='S161'),
 ('without_meningioma',lambda r:r[6]=='extension' and r[:2]!=['S144','2023']),
 ('without_backbone_or_FMC',lambda r:r[6]=='extension' and r[0] not in ('S122','S144')),
 ('exclude_shared_group',lambda r:r[6]=='extension' and r[0] not in ('S104','S161')),
 ('first_FMC_only',lambda r:r[6]=='extension' and r[2]!='HeMIS-style U-Net'),
 ('two_tables_one_each',lambda r:r[6]=='extension' and r[7]=='1'),('RMM_printed',lambda r:r[6]!='preprint'),('RMM_swapped',lambda r:r[6]!='preprint'),('plus_preprint',lambda r:r[6]!='mask sensitivity'),('all_printed',lambda r:True),('without_S104',lambda r:r[6]=='extension' and r[0]!='S104'),('without_S060',lambda r:r[6]=='extension' and r[0]!='S060'),('without_S027',lambda r:r[6]=='extension' and r[0]!='S027')]:
 p=read('pair_index')+[r[:5] for r in series if keep(r)]
 g=read('subsets')+[l[:] for l in grids]
 if label=='incremental_GSS':
  g.extend(l for l in read('other_profiles')[1:] if l[0]=='S161')
  for l in p:
   if l[0]=='S161':l[2]=l[2].replace(' control',' + GSS')
 if label=='RMM_swapped':
  for r in g:
   if r[0]=='S187':r[5],r[6]=r[6],r[5]
 with tempfile.TemporaryDirectory() as work:
  folder=Path(work)
  for n,a in [('pair_index',p),('subsets',g)]:write(folder/(n+'.csv'),a)
  shutil.copyfile(D/'paired_stress_test.csv',folder/'paired_stress_test.csv')
  code=(D/'paired_update.py').read_text()
  if label!='expanded':code=code.split('# Exact multinomial')[0]
  (folder/'compute.py').write_text(code)
  subprocess.run([sys.executable,str(folder/'compute.py')],check=True)
  def result(name):return list(csv.reader((folder/(name+'.csv')).open()))
  v=result('sensitivity')
  if not overall:overall.append(['analysis']+v[0])
  for r in v[1:]:
   if r[0] in ('all','drop ET_15','drop ET_or_WT_and_TC','drop backbone_edition','positive both','increase above 1.00'):overall.append([label]+r)
  if label=='incremental_GSS':write(D/'incremental_results.csv',result('results'))
  if label in ['expanded','all_printed','RMM_swapped']:
   for f in folder.glob('*.csv'):
    if f.stem not in ['paired_stress_test','pair_index','subsets']:shutil.copyfile(f,D/(label+'_'+f.name))
  print(label,v[1][1:5])
write(D/'comparison.csv',overall)
