from pathlib import Path
import subprocess,json,time,datetime as dt,hashlib,urllib.parse as u
D=Path(__file__).resolve().parent
raw=D/'raw';raw.mkdir(exist_ok=True)
task='TITLE_ABS:("brain tumor" OR "brain tumour" OR glioma* OR BraTS OR glioblastoma*) AND TITLE_ABS:segment*'
inc='TITLE_ABS:("missing modalities" OR "missing modality" OR "missing sequences" OR "missing sequence" OR "missing MRI" OR "incomplete MRI" OR "incomplete multimodal" OR "incomplete multi-modal" OR "incomplete modalities" OR "missing MR" OR "missing inputs" OR "modality missing" OR "modality-agnostic" OR "incomplete MR" OR "modality dropout" OR "missing contrasts" OR "missing MRI modalities" OR "incomplete brain tumor" OR "arbitrary modalities")'
model='TITLE_ABS:(mmFormer OR RFNet OR M2FTrans OR "M²FTrans" OR M2SegMamba OR HeMIS OR "M3AE" OR "modality-incomplete" OR "missing multimodal" OR "missing multi-modal")'
ep='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'
oa='https://api.openalex.org/works?'
queries={k:(ep,dict(query=task+' AND '+q+' AND FIRST_PDATE:[2018-01-01 TO 2026-12-18]',format='json',pageSize=500,resultType='core')) for k,q in [('EP1',inc),('EP2',model)]}
for k,q in [('OA1','(brain OR glioma OR BraTS OR glioblastoma) AND (tumor OR tumour OR glioma OR BraTS OR glioblastoma) AND segmentation AND (missing OR incomplete OR "modality agnostic" OR "modality dropout")'),('OA2','(mmFormer OR M2FTrans OR M2SegMamba OR RFNet) AND (MRI OR brain OR segmentation OR glioma)')]:
 queries[k]=(oa,{'filter':'from_publication_date:2018-01-01,to_publication_date:2026-12-18,title.search:'+q,'per_page':200,'select':'id,doi,title,publication_year,open_access,primary_location'})
if __name__=='__main__':
 for k,(uri,args) in queries.items():
  pos='*';seen=0
  for i in range(1,501):
   url=uri+u.urlencode({**args,('cursorMark' if k.startswith('EP') else 'cursor'):pos})
   f=raw/f'{k}-{i}.json'
   if not f.exists():
    p=subprocess.run(['curl','-sSL','--fail-with-body','--max-time','60','--retry','1',url],capture_output=True)
    if p.returncode:print(k,p.stderr[:150],p.stdout[:230],flush=True);break
    try:json.loads(p.stdout)
    except:print(k,p.stdout[:150]);break
    f.write_bytes(p.stdout)
   data=json.loads(f.read_bytes())
   if k.startswith('EP'):n=data['hitCount'];a=data['resultList']['result'];pos=data.get('nextCursorMark')
   else:n=data['meta']['count'];a=data['results'];pos=data['meta'].get('next_cursor')
   seen+=len(a);print(k,i,seen,n,flush=True)
   f.with_suffix('.log').write_text(json.dumps(dict(date=dt.datetime.now(dt.timezone.utc).isoformat(),request=url,total=n,returned=len(a),sha256=hashlib.sha256(f.read_bytes()).hexdigest()),indent=2))
   if seen>=n or not a or not pos:break
   time.sleep(1)
