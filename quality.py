"""Conservative classification of the extracted comparisons. Row numbers refer to ablations.csv."""
from stress import read,save,Counter,index,G,key,regs
from collections import defaultdict
ab=read('ablations')
# Positive list of named operator, placement and depth contrasts. See the accompanying codebook.
op={2,3,5,18,19,23,24,25,30,32,33,34,35,45,46,54,55,59,69,74,76,145,147,165,166,192,193,207,208,219,220,*range(77,84),*range(185,189)}
bundles={8,9,10,11,17,31,42,43,167,170,171,190,195,196,197,201,213}
training={7,12,13,15,20,21,22,37,38,40,41,47,48,49,50,51,52,53,72,119,120,121,126,127,158,159,176,177,178,179,180,189,191,194,198,199,210,211,222,223,225,*range(26,30),*range(84,114),115,116}
def tag(i):
 if i in op:return 'operator or location'
 if i in bundles:return 'combined or ambiguous'
 if i in training:return 'training or correction'
 if 151<=i<=154:return 'input sets only'
 return 'other component or setting'
def code(d,k,l):return d.setdefault(k,l+str(len(d)+1).zfill(3))
exp={};ref={};end={};conditions={};out=[]
for i,r in enumerate(ab,1):
 s,y,a,b=key(r);scope=(s,r['table'],y,r['scope'])
 v=code(exp,scope+(a,b),'E')
 c=code(ref,scope+(a,),'C')
 z=code(end,scope+(b,),'V')
 evidence=r['caveat']
 out.append(dict(id=i,comparison=v,control=c,endpoint=z,source=s,edition=y,table=r['table'],scope=r['scope'],reference=a,variant=b,group=tag(i),metric=r['metric'],same_cases='unknown',shared_evaluation_protocol='yes' if i in (195,196,197,224,225,226,227) else 'unknown',fixed_checkpoint_across_masks='unknown',same_training='no' if i in training or i in {114,190,195,196,197} else 'unknown',same_preprocessing='unknown',same_postprocessing='no' if i==4 else 'unknown',same_padding='no' if i==17 else 'unknown',same_width='unknown',same_parameter_count='no' if i in {30,76} else 'yes' if i==32 else 'unknown',evidence=evidence,locator=r['url']))
 assert conditions.setdefault(v,tag(i))==tag(i)
review={a['comparison']:a for a in read('protocol_review')}
for z in out:
 a=review.get(str(z['comparison']))
 if a:
  assert (z['source'],z['table'],z['edition'])==(a['source'],a['table'],a['edition'])
  for col in ['same_cases','shared_evaluation_protocol','fixed_checkpoint_across_masks','same_preprocessing','same_postprocessing','same_parameter_count']:
   z['same_subject_ids' if col=='same_cases' and 'out'=='p' else col]=a[col]
  z['review_note']=a['notes']
 else:
  z['review_note']='Outside targeted check'
  if 'out'=='p':
   for col in ('same_preprocessing','same_postprocessing','same_parameter_count'):z[col]='not reassessed'
save('contrast_quality',out)
print('comparison IDs',len(exp),'controls',len(ref),'endpoints',len(end),Counter(conditions.values()),'operator reports',len(set(r['source'] for r in out if r['group'].startswith('operator'))))
sources={r['source']:r for r in read('sources')}
grid={(r['source'],r['BraTS'],r['configuration']):r for r in read('subsets')}
p=[];allpairs=index+[dict(r,BraTS='2015') for r in index if r['source']=='gg' and r['BraTS']=='2018']
for n,r in enumerate(allpairs,1):
 s,y,a,b=key(r);x=grid[s,y,a];d=sources[s]
 opclass={'sfu':'fusion plus padding','gg':'group self-support and training schedule','pndc':'prediction correction','passion':'training under unequal availability','mavp':'prompt adaptation','few':'pretraining','corr':'correlation representation','mg':'adaptive fusion and regularization'}[s]
 provenance={'gg':'Retrained mmFormer. Sec. 4.2, epoch 300 vs repeated reloads.' if a.startswith('mm') else 'RFNet scheme. Independent control run unverified. Sec. 4.2.','mg':'New experiments in Table 4.' if y=='2023' else 'Table 1 internal baseline. Edition inferred from Table 3.','mavp':'Retrained mmFormer on authors partition. Implementation details.'}.get(s,'Within-report reference. Independent control run unverified.')
 alias=''
 for t in allpairs:
  if key(t)==key(r):continue
  u=G[key(r)[:3]];w=G[key(t)[:3]]
  agree=sum(u[m][j]==w[m][j] for m in u for j in regs)
  if agree>=44:alias={'2018':'A','2020':'B'}[y] if a.startswith('RF') else 'C'
 p.append(dict(pair=n,series='primary' if n<=26 else 'extension',source=s,edition=y,table=x['table'],reference=a,variant=b,intervention=opclass,backbone_subset=int(a.startswith(('mmFormer','M2FTrans'))),overlap=alias,control_basis=provenance,shared_evaluation_protocol='yes' if s=='mg' and y=='2023' else 'unknown',protocol=d['cohort_or_comment'],ET_small={'mavp':'ET below 500 reassigned. Implementation details.','pndc':'Example below 500. Methods, p. 6.'}.get(s,'unknown'),threshold_same_arms='unknown',empty_target_scoring='unknown',same_subject_ids='unknown',fixed_checkpoint_across_masks='unknown',evidence_copy=x['url']))
review={a['comparison']:a for a in read('protocol_review')}
for z in p:
 a=review.get(str(z['pair']))
 if a:
  assert (z['source'],z['table'],z['edition'])==(a['source'],a['table'],a['edition'])
  for col in ['same_cases','shared_evaluation_protocol','fixed_checkpoint_across_masks','same_preprocessing','same_postprocessing','same_parameter_count']:
   z['same_subject_ids' if col=='same_cases' and 'p'=='p' else col]=a[col]
  z['review_note']=a['notes']
 else:
  z['review_note']='Outside targeted check'
  if 'p'=='p':
   for col in ('same_preprocessing','same_postprocessing','same_parameter_count'):z[col]='not reassessed'
save('pair_protocols',p)
assert Counter(a['overlap'] for a in p)=={'':22,'A':2,'B':2,'C':2}
