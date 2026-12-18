"""Reconstruct retrieval trace from the archived API responses. No network calls."""
import csv,hashlib,json,re,unicodedata,collections
from pathlib import Path
p=Path(__file__).parent
def read(n):return list(csv.DictReader((p/(n+'.csv')).open()))
def norm(s):return re.sub('[^0-9a-z]','',unicodedata.normalize('NFKD',s.lower()))
def doi(s):return re.sub('^.*doi.org/','',s or '').lower()
for r in read('manifest'):
 assert hashlib.sha256((p/'raw'/r['file']).read_bytes()).hexdigest()==r['sha256']
for line in (p/'plan.sha256').read_text().splitlines():
 sha,k=line.split();assert sha==hashlib.sha256((p/k).read_bytes()).hexdigest()
def get(n):return json.loads((p/'raw'/(n+'.json')).read_text())
hits=[]
for db in ('OA1','OA2','PM1','PM2','OA3'):
 if db.startswith('OA'):
  a=get(db+'-1');assert a['meta']['count']==len(a['results'])
  for i,r in enumerate(a['results'],1):hits.append((db,i,r['title'],doi(r['doi']),r['id']))
 else:
  b=get(db+'-esummary0')['result'];q=get(db+'-esearch0')['esearchresult']
  assert b['uids']==q['idlist'] and len(b['uids'])==int(q['count'])
  for i,uid in enumerate(b['uids'],1):
   r=b[uid];ids={x['idtype']:x['value'] for x in r['articleids']}
   hits.append((db,i,r['title'],doi(ids.get('doi')),'https://pubmed.ncbi.nlm.nih.gov/'+uid+'/'))
trace=read('retrieval');seen=set();ds={};ns={}
assert len(trace)==len(hits)==383
for x,(db,i,t,d,url) in zip(trace,hits):
 k=ds.get(d) or ns.get(norm(t)) or 'S%03d'%(len(seen)+1)
 if d:ds[d]=k
 ns[norm(t)]=k;seen.add(k)
 assert (db,str(i),k,t,d,url)==tuple(x[l] for l in ('query','rank','id','title','doi','url'))
screen=read('screen')
assert {x['id'] for x in screen}==seen and len(screen)==len(seen)==219
assert {x['id'] for x in screen if x['status']=='pending'}=={x['id'] for x in read('../DOI_requests')}
print('Retrieval and linkage verified.',collections.Counter(x['status'] for x in screen))
