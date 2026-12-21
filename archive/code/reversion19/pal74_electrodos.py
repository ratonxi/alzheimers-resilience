"""Bipolar PAL1 recordings only. Verify S3 and the OpenNeuro release tag, exporting aggregate checks."""
from pal74_orden import *
import io
K='ds005059';P=C/'edf';P.mkdir(exist_ok=True,parents=True)
G='https://raw.githubusercontent.com/OpenNeuroDatasets/ds005059/1.0.6/'
def manifest():
 p=P/'public.json'
 if p.exists():return json.loads(p.read_bytes())
 q={'list-type':'2','prefix':K+'/','max-keys':'1000'}
 t=[]
 for _ in range(10):
  x=ET.fromstring(get(S,q))
  for r in x.findall('.//{*}Contents'):
   u=r.find('{*}Key').text
   if u.endswith(('_electrodes.json','bipolar_ieeg.json','bipolar_ieeg.edf','bipolar_channels.tsv')):
    assert re.fullmatch('[a-zA-Z0-9._/-]+',u)and '..'not in u
    t.append(dict(key=u,size=int(r.find('{*}Size').text),etag=r.find('{*}ETag').text.strip('"')))
  if x.find('{*}IsTruncated').text=='false':break
  q['continuation-token']=x.find('{*}NextContinuationToken').text
 data={}
 for r in t:
  key=sid(r)
  h=data.setdefault(key,{})
  tag=next(v for v in ('electrodes','channels','json','edf')if v in r['key'].rsplit('/',1)[1])
  assert tag not in h
  h[tag]=r
 ev={sid(v):v for v in files(K,'_events.tsv')}
 assert len(ev)==142
 records=[]
 for k,h in sorted(data.items()):
  if 'edf'not in h:continue
  assert sorted(h)==['channels','edf','electrodes','json']
  h['events']=ev[k];records.append(h)
 assert len(records)==140
 atomic(p,json.dumps(records,sort_keys=True).encode())
 return records
def github(name,limit=250000):
 assert name.startswith(K+'/')and'..'not in name
 for j in range(5):
  try:
   with requests.get(G+name[len(K)+1:],stream=True,timeout=27)as r:
    if r.status_code==404:return None
    r.raise_for_status()
    size=int(r.headers.get('Content-Length',0))
    if size>limit:return None
    u=next(r.iter_content(chunk_size=limit+1))
    if len(u)>limit:return None
    return u
  except requests.RequestException:
   if j>=4:raise
   time.sleep(2**j)
def loc(i,ext):return P/f'archivo_{i:03}.{ext}'
def region(i):
 f=loc(i,'tsv')
 return list(csv.DictReader(f.read_text(encoding='utf-8-sig').splitlines(),delimiter='\t'))if f.exists()else[]
def params(i):return json.loads(file(manifest()[i]['json']).read_bytes())
def ch(i):return rows(manifest()[i]['channels'])
def metadata(i):
 m=manifest()[i]
 p=loc(i,'json')
 if p.exists():return json.loads(p.read_bytes())
 info={}
 for k in ('events','channels','json','electrodes'):
  v=m[k];info[k]=download(v)
  if k=='events':
   g=github(v['key'],1_000_000)
   if g is not None:
    atomic(loc(i,'tag_events'),g)
    info['events_tag']=int(digest(g)==info[k])
    if not info['events_tag']:
     l=rows(v);r=list(csv.DictReader(g.decode('utf-8-sig').splitlines(),delimiter='\t'))
     assert len(l)==len(r)
     diffs={k:sum(z[k]!=w.get(k)for z,w in zip(l,r))for k in l[0]}
     info.update({'dif_'+k:n for k,n in diffs.items()if n})
     info['version_anexo']=digest(g)
   else:info['events_tag']=-1
 ed=m['electrodes']['key'][:-4]+'tsv'
 s=github(ed)
 if s:
  assert b'name\t'in s[:24]
  atomic(loc(i,'tsv'),s)
 info['tags']=digest(s)if s else''
 h=github(m['edf']['key'],1024)
 if h:
  assert b'objects/'in h or b'oid sha256:'in h or re.search(rb'SHA256E?-s',h)
  a=re.search(rb'(?:--|sha256:)([a-f0-9]{64})',h)
  info['sha_esperado']=a[1].decode()if a else''
 else:info['sha_esperado']=''
 info['tam']=m['edf']['size'];info['ordinal']=i
 atomic(p,json.dumps(info,sort_keys=True).encode())
 return info
def inspect_all():
 a=manifest()
 b=[];groups=Counter();labs=defaultdict(Counter)
 for i,m in enumerate(a):
  if not loc(i,'json').exists():continue
  z=json.loads(loc(i,'json').read_bytes());t=params(i);w=ch(i);r=region(i)
  for k in ('ind.region','das.region','stein.region','hemisphere'):
   labs[k].update(q.get(k,'')for q in r)
  fields={'hz':t['SamplingFrequency'],'linea':t['PowerLineFrequency'],'n_canales':len(w),
        'n_electrodos':len(r),'segundos':t['RecordingDuration'],'esperado':int(bool(z['sha_esperado']))}
  if r:
   electrode={q['name']for q in r}
   for delimiter in ('-','_',' '):
    count=sum(len(x['name'].split(delimiter))==2 and all(u in electrode for u in x['name'].split(delimiter)) for x in w)
    groups[delimiter]+=count
  b.append(fields)
 if not len(b):return
 x=pd.DataFrame(b);print(x.groupby(['hz','linea'],dropna=False).size(),flush=True)
 print(x[['n_canales','n_electrodos','segundos','esperado']].agg(['min','max','sum']),len(b),groups,flush=True)
 for k,v in labs.items():print(k,len(v),v.most_common(5),[(lab,count)for lab,count in v.items()if re.search('temporal|ippoc|inferiortemp|entorhin|fusiform',lab or'',re.I)][:12],flush=True)
def run():
 a=manifest()
 with ThreadPoolExecutor(max_workers=5)as pool:
  b=[]
  for j,u in enumerate(pool.map(metadata,range(len(a)))):
   b.append(u)
   if (j+1)%15==0:print('Verificados',j+1,'de',len(a),flush=True)
 inspect_all()
 x=pd.DataFrame(b)
 cols='channels electrodes events events_tag json ordinal sha_esperado tags tam dif_duration dif_response_time version_anexo'.split()
 assert set(x.columns)==set(cols)
 write(x[cols],'electrodos')
if __name__=='__main__':run()
