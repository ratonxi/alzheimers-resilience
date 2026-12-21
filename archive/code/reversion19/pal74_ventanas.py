"""Public PAL1. Selection only from timestamps, table structure and header. No text used for features."""
from pal74_cabecera import *
import shutil,contextlib,tempfile
@lru_cache(maxsize=1)
def filelist():return manifest()
@lru_cache(maxsize=1)
def ids():return sorted(sid(q)for q in files(K))
def select(i):
 m=filelist()[i];q=m['events'];counts=Counter()
 z=list(order(K,q,'eventos',identifier(q),ids().index(sid(q)),counts))
 t=fetch(i);ok=valid(t)
 assert t['continuous'] and np.all(ok[:-1]) and not ok[-1]
 assert t['length']==m['edf']['size'] and np.unique(t['samples'][ok]).size==np.unique(t['dim'][ok]).size==1
 assert t['ch'][ok].tolist()==[r['name']for r in ch(i)]
 assert np.all(t['lo'][ok]<t['hi'][ok])and np.all(t['raw_lo'][ok]<t['raw_hi'][ok])
 rate=float(t['samples'][0])/t['period'];n=int(t['records'])*int(t['samples'][0])
 def check(a):
  seq=a['s']+a['p']
  samp=np.array([val(v['sample'])for v in seq])
  assert all(float(v['sample'])==s for v,s in zip(seq,samp))
  a['offset']=samp
  span=np.ptp(samp/rate-np.r_[a['a'],a['b']])
  a['fine']=span<=.010
  if np.any(np.diff(samp)<=0):return 'orden'
  if samp.min()/rate<1 or (n-samp.max())/rate<2:return 'margen'
  if span>.050:return 'deriva'
  return 'util'
 check0=Counter(check(a)for a in z)
 good=[a for a in z if check(a)=='util']
 inv=any(a['offset'][0]<=b['offset'][-1] for a,b in zip(z[1:],z))
 if inv:good=[]
 all_events=[val(v['sample'])for v in rows(q)if v['trial_type']in ('STUDY_PAIR','TEST_PROBE','PROBE_START')and val(v['list'])>0]
 full=len(all_events)==len(z)*12 and min(all_events,default=0)>=0 and max(all_events,default=n)<n
 wide=bool(len(good)>=10 and full and len(z)==len(good)and all(a['fine']for a in good))
 info=dict(archivos=1,completas=len(z),mal_orden=check0['orden'],margen=check0['margen'],deriva=check0['deriva'],solapa=int(inv),
   tras_solape=len(good),con_soporte=int(len(good)>=5),estricta=int(wide),listas=len(good)if len(good)>=5 else 0,
   listas_estrictas=len(good)if wide else 0,n_c=int(ok.sum()),peso=m['edf']['size'])
 return (good if len(good)>=5 else []),info,t,rate
def run():
 a=[];b=[];c=[];e=[]
 for i,m in enumerate(filelist()):
  z,q,_,_=select(i);a.append(q)
  if z:b.append(z[0]['person'])
  if q['estricta']:c.append(z[0]['person'])
  if q['completas']:e.append(identifier(m['events']))
 t=pd.DataFrame(a)
 t.to_parquet(P/'validez.parquet',index=False)
 r=t.sum().to_dict();r.update(personas=len(set(e)),analizables=len(set(b)),estrictas=len(set(c)),bytes_admitidos=t.loc[t.con_soporte==1,'peso'].sum())
 write([r],'seleccion');print(r,flush=True)
def obtain(i,p):
 m=filelist()[i]['edf'];name=m['key'];size=m['size']
 assert name.startswith(K+'/')and name.endswith('bipolar_ieeg.edf')and re.fullmatch('[a-zA-Z0-9._/-]+',name)and'..'not in name
 assert shutil.disk_usage(P).free>size+5_000_000_000
 expected=json.loads(loc(i,'json').read_bytes())['sha_esperado']
 assert re.fullmatch('[a-f0-9]{64}',expected)
 for j in range(10):
  start=p.stat().st_size
  if start==size:break
  assert start<size
  try:
   with requests.get(S+name,headers={'Range':f'bytes={start}-{size-1}','Accept-Encoding':'identity'},timeout=(25,70),stream=True)as r:
    r.raise_for_status()
    assert (r.status_code==206 and r.headers.get('Content-Range')==f'bytes {start}-{size-1}/{size}')or (r.status_code==200 and start==0)
    if 'Content-Length'in r.headers:assert int(r.headers['Content-Length'])==size-start
    with p.open('ab') as v:
     for block in r.iter_content(1024*1024):v.write(block)
  except requests.RequestException as exc:
   print('Reintento',i,j,type(exc).__name__,flush=True)
   if j>=9:raise RuntimeError('No se pudo completar')from None
   time.sleep(min(2**j,15))
 assert p.stat().st_size==size
 with p.open('rb') as f:
  sha=hashlib.file_digest(f,'sha256').hexdigest()
 assert sha==expected
 with p.open('rb') as f:
  h=loc(i,'header').read_bytes()
  assert f.read(len(h))[184:]==h[184:]
 return sha
@contextlib.contextmanager
def localfile(i):
 with tempfile.NamedTemporaryFile(prefix=f'pal{i:03}_',dir=P,suffix='.parcial',delete=False)as f:p=Path(f.name)
 try:yield p,obtain(i,p)
 finally:
  assert p.resolve().parent==P.resolve()and p.name.startswith(f'pal{i:03}_')and p.name.endswith('.parcial')
  p.unlink(missing_ok=True)
if __name__=='__main__':run()
