"""Verify EDF channel order, clock and sample offsets, without keeping the first 184 bytes."""
from pal74_electrodos import *
from functools import lru_cache
def fields(header):
 b=header
 n=int(b[252:256]);size=int(b[184:192]);assert size==len(b)==(n+1)*256
 num=int(b[236:244]);period=float(b[244:252])
 p=256;u={}
 for label,step in zip(('ch','tr','dim','lo','hi','raw_lo','raw_hi','prefilter','samples','reserved'),(16,80,8,8,8,8,8,80,8,32)):
  a=np.array([b[j:j+step].decode('latin1').strip()for j in range(p,p+n*step,step)])
  if label in ('lo','hi','raw_lo','raw_hi'):a=a.astype(float)
  if label=='samples':a=a.astype(int)
  u[label]=a;p+=n*step
 assert p==size
 u.update(n=n,header=size,records=num,period=period,length=size+num*2*int(u['samples'].sum()),continuous=not b[192:236].startswith(b'EDF+D'))
 return u
def fetch(i):
 m=manifest()[i]['edf'];p=loc(i,'header')
 if not p.exists():
  for j in range(5):
   try:
    with requests.get(S+m['key'],headers={'Range':'bytes=0-262143'},stream=True,timeout=30)as r:
     r.raise_for_status()
     assert r.status_code==206 and r.headers['Content-Range'].endswith('/'+str(m['size']))
     b=r.content
     size=int(b[184:192])
     assert 256<=size<=len(b)
     h=bytes(184)+b[184:size]
     atomic(p,h);break
   except requests.RequestException:
    if j==4:raise
    time.sleep(2**j)
 return fields(p.read_bytes())
def valid(t):
 return t['ch']!='EDF Annotations'
def align(i):
 t=fetch(i);ok=valid(t)
 tags=t['ch'][ok];w=ch(i);r=params(i)
 desired=[v['name']for v in w];order=tags.tolist()==desired
 hz0=float(r['SamplingFrequency'])
 hz=t['samples'][ok]/t['period']
 times=rows(manifest()[i]['events'])
 cells=[z for z in times if z['trial_type']in ('STUDY_PAIR','TEST_PROBE','PROBE_START')and val(z['list'])>0]
 picks=np.array([float(z['sample'])for z in cells])
 onset=np.array([float(z['onset'])for z in cells])
 def delta(rate):return np.max(abs(picks-onset*rate),initial=0.)
 return dict(n=len(tags),canales=len(w),mismo_orden=order,mismo_conjunto=set(desired)==set(tags),exactos=sum(u==v for u,v in zip(desired,tags)),
   distintos=len(set(tags)),duracion=t['period']*t['records'],reportada=float(r['RecordingDuration']),
   EDF=hz[0],anotada=hz0,linea=r['PowerLineFrequency'],EDF_max=np.max(hz),paso=t['period'],bloques=t['records'],digital=t['raw_lo'][ok].min(),digital_max=t['raw_hi'][ok].max(),
   minimo=t['lo'][ok].min(),maximo=t['hi'][ok].max(),unidades=','.join(sorted(set(t['dim'][ok]))),continuo=t['continuous'],tamano=t['length']==manifest()[i]['edf']['size'],
   eventos=len(picks),delta_edf=delta(hz[0]),delta_anotada=delta(hz0),soporte=((picks.min(initial=0)>=0)and(picks.max(initial=0)<t['samples'][ok][0]*t['records'])))
def run():
 a=manifest();records=[]
 with ThreadPoolExecutor(max_workers=4)as pool:
  for i,t in enumerate(pool.map(fetch,range(len(a)))):
   if (i+1)%25==0:print('Leídas',i+1,flush=True)
 for i in range(len(a)):
  if loc(i,'json').exists():records.append(dict(ordinal=i,**align(i)))
 print('Registros',len(records),flush=True)
 if records:
  x=pd.DataFrame(records);x.to_parquet(P/'cabeceras.parquet',index=False)
  print(x.groupby(['mismo_orden','mismo_conjunto','continuo','tamano','unidades','soporte']).size())
  print(x.groupby(['EDF','anotada','linea','paso']).agg(n=('n','size'),delta_edf=('delta_edf','max'),delta_anotada=('delta_anotada','max'),canales_min=('n','min'),canales_max=('n','max')).to_string(),flush=True)
  print('filas sin eventos',sum(x.eventos==0),'repetidos',sum(x.n!=x.distintos))
  if len(x)==len(a):
   r=x.groupby(['EDF','anotada','linea','paso','unidades'],as_index=False,dropna=False).agg(sesiones=('n','size'),delta_edf=('delta_edf','max'),delta_anotada=('delta_anotada','max'),
        canales_min=('n','min'),canales_max=('n','max'),canales=('n','sum'),archivo_ok=('tamano','sum'),orden_ok=('mismo_orden','sum'),tiempo_ok=('soporte','sum'))
   write(r,'cabeceras')
if __name__=='__main__':run()
