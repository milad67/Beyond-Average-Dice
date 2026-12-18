from retrieve import *
import re
for k,(uri,args) in list(queries.items())[:2]:
 term=re.sub(r'TITLE_ABS:\(([^)]*)\)',lambda m:'('+' OR '.join(x+'[tiab]' for x in m[1].split(' OR '))+')',args['query'].replace('TITLE_ABS:segment*','segment*[tiab]').split(' AND FIRST')[0])+' AND ("2018/01/01"[dp] : "2026/12/18"[dp])'
 def get(name,query):
  url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+name+'.fcgi?'+u.urlencode(dict(db='pubmed',retmode='json',**query))
  f=raw/(k.replace('EP','PM')+'-'+name+str(j if name=='esummary' else 0)+'.json')
  if not f.exists():
   p=subprocess.run(['curl','-sSL','--fail-with-body','--max-time','40',url],capture_output=True)
   if p.returncode:print(k,p.stderr[:100],p.stdout[:180]);return
   data=json.loads(p.stdout);f.write_bytes(p.stdout)
   f.with_suffix('.log').write_text(json.dumps(dict(date=dt.datetime.now(dt.timezone.utc).isoformat(),request=url,sha256=hashlib.sha256(f.read_bytes()).hexdigest()),indent=2))
   time.sleep(.6)
  return json.loads(f.read_bytes())
 a=get('esearch',{'term':term,'retmax':9999})
 if not a:continue
 b=a['esearchresult'];print(k,b['count'],str(b.get('warninglist'))[:160],flush=True)
 for j in range(0,len(b['idlist']),100):
  d=get('esummary',dict(id=','.join(b['idlist'][j:j+100]),retstart=0) if not j else dict(id=','.join(b['idlist'][j:j+100]),retstart=0,version='2.0'))
