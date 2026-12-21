from cohortes_abiertas import *
import gzip,tarfile,struct
def get(r):
 path=DIR/('GSE'+r['serie'])/r['archivo'];url=r['url'];tmp=Path(str(path)+'.part')
 for trial in range(5):
  try:
   if path.exists():break
   total=tmp.stat().st_size if tmp.exists() else 0
   with requests.get(url,stream=True,timeout=(20,125),headers={'Range':f'bytes={total}-','Accept-Encoding':'identity'}) as req:
    req.raise_for_status()
    size=int(req.headers.get('Content-Range','/0').split('/')[-1]) if req.status_code==206 else int(req.headers.get('Content-Length',0))
    with open(tmp,'ab' if req.status_code==206 else 'wb') as h:
     for block in req.iter_content(2**20):h.write(block)
    if size:assert tmp.stat().st_size==size
   tmp.replace(path);break
  except Exception as e:print(r['archivo'],'reintento',trial,str(e)[:100]);time.sleep(2**trial)
 if not path.exists():return None
 with path.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
 print(r['archivo'],path.stat().st_size,sha,flush=True)
 if path.name.endswith('series_matrix.txt.gz'):
  with gzip.open(path,'rt',encoding='utf-8',errors='replace') as f:
   lines=[l for l in f if l.startswith(('!Series_title','!Sample_title','!Sample_geo_accession','!Sample_characteristics','!Sample_source_name','!Series_summary','!Sample_supplementary_file','!Series_pubmed_id','!Series_overall_design'))]
   (path.parent/'meta.txt').write_text(''.join(lines),encoding='utf-8')
 if path.name.endswith(('.tar','.tar.gz')):
  with tarfile.open(path,'r:*') as tar:
   rows=[(m.name,m.size) for m in tar if m.isfile()]
   (path.parent/'miembros.txt').write_text('\n'.join(f'{a}\t{b}' for a,b in rows),encoding='utf8')
  print(path.name,len(rows),rows[:2])
 return [r['serie'],path.name,path.stat().st_size,sha,url]
if __name__=='__main__':
 nums=sys.argv[1:]
 with open(R/'geo.tsv',encoding='utf8') as f:rows=list(csv.DictReader(f,delimiter='\t'))
 jobs=sorted([u for u in rows if u['serie'] in nums],key=lambda r:(r['tipo']!='matrix',nums.index(r['serie'])))
 with ThreadPoolExecutor(max_workers=2) as p:results=[r for r in p.map(get,jobs) if r]
 with open(R/('fuentes_geo'+nums[0]+'.tsv'),'w',encoding='utf8',newline='') as h:
  w=csv.writer(h,delimiter='\t');w.writerow(['serie','archivo','bytes','sha256','url']);w.writerows(results)
