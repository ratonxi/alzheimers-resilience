"""Crea medidas por persona desde registros ya publicados. No requiere software EEG."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import io,signal
import hashlib,json
from concurrent.futures import ThreadPoolExecutor
P=Path(__file__).resolve().parent
b=P/'fuentes'
out=P/'entrada';out.mkdir(exist_ok=True)
elect='Fp1 Fp2 F3 F4 C3 C4 P3 P4 O1 O2 F7 F8 T3 T4 T5 T6 Fz Cz Pz'.split()
idx=lambda s: [elect.index(x) for x in s.split()]
front,par,temp,occ=map(idx,['F3 F4 Fz','P3 P4 Pz','T3 T4 T5 T6','O1 O2'])
def check(z):
 assert z['srate']==500 and z['nbchan']==19
 assert [t['labels'] for t in z['chanlocs']]==elect
def events(z):
 e=z['event']
 return [e] if isinstance(e,dict) else list(e)
def clean(z):
 x=z['data']
 assert x.shape==(19,z['pnts']) and np.isfinite(x).all()
 cuts=[0]+[int(ev['latency']) for ev in events(z) if str(ev['type']).strip()=='boundary']+[x.shape[1]]
 starts=np.array([i for a,b1 in zip(cuts,cuts[1:]) for i in range(a,b1-1999,2000)],int)
 y=np.stack([x[:,i:i+2000] for i in starts]).astype(float)
 y-=y.mean(axis=1,keepdims=True)
 pp=np.ptp(y,axis=2)
 ok=(pp.max(axis=1)<250)&(np.median(pp,axis=1)>1)
 return y[ok],len(starts),len(cuts)-2
def dwpli(z):
 # z: época, sensor, frecuencia. Se promedia al final sobre frecuencias y pares.
 a,c=np.triu_indices(19,1)
 I=(z[:,a,:]*z[:,c,:].conj()).imag
 s2=(I**2).sum(axis=0)
 num=I.sum(axis=0)**2-s2
 den=np.abs(I).sum(axis=0)**2-s2
 v=np.divide(num,den,out=np.full_like(num,np.nan),where=den>0)
 M=np.zeros((19,19)); M[a,c]=np.nanmean(v,axis=1)
 return M+M.T
def calc(y):
 y=y-y.mean(axis=-1,keepdims=True)
 f=np.fft.rfftfreq(2000,1/500)
 Z=np.fft.rfft(y*np.hanning(2000),axis=-1)
 P=(abs(Z)**2).mean(axis=(0,1))
 def band(lo,hi):return (f>=lo)&(f<hi)
 def power(lo,hi):return P[band(lo,hi)].sum()
 m=dwpli(Z[:,:,band(8,13)])
 def fp(fr):return m[np.ix_(fr,par)].mean()
 return dict(rapido=np.log(power(8,30)/power(2,8)),fp=fp(front),tp=fp(temp),
             at=np.log(power(8,13)/power(4,8)),alpha=np.log(power(8,13)),lenta=np.log(power(2,8)),
             frontal=np.log((abs(Z[:,front][:,:,band(8,13)])**2).mean()),
             posterior=np.log((abs(Z[:,par][:,:,band(8,13)])**2).mean())),m
def rest(sub):
 z=io.loadmat(b/'eeg'/(sub+'.set'),simplify_cells=True)
 check(z)
 assert str(z['subject']).strip().replace('sub-','').zfill(3)==sub[-3:],(sub,z['subject'])
 y,n,k=clean(z)
 res=dict(id=sub,seg=z['pnts']/500,epocas=n,limpias=len(y),cortes=k)
 if len(y)<48:return res,np.full((19,19),np.nan)
 y=y[np.linspace(0,len(y)-1,48).round().astype(int)]
 rr,M=calc(y);res.update(rr)
 for j,half in enumerate(np.split(y,2)):
  res.update({k+str(j+1):v for k,v in calc(half)[0].items() if k in ['rapido','fp','tp']})
 return res,M
def snr(x,idxs,hz):
 y=x[idxs]
 y=y-y.mean(axis=1,keepdims=True)
 q=(abs(np.fft.rfft(y*np.hanning(4000),axis=-1))**2).mean(axis=0)
 # 8 s, resolución 0.125 Hz, 12 vecinos a 0.375-1 Hz
 near=hz*8+np.r_[-8:-2,3:9]
 return 10*np.log10(q[hz*8]/q[near].mean())
def light(sub):
 f=b/'luz'/sub
 z=io.loadmat(f.with_suffix('.set'),simplify_cells=True)
 check(z)
 assert z['subject']==sub[-3:] and z['filename'].startswith(sub+'_')
 # Los punteros .data de EEGLAB son antiguos. Usar ficheros BIDS hermanos de tamaño compatible.
 x=np.fromfile(f.with_suffix('.fdt'),dtype='<f4').reshape(-1,19).T.astype(float)
 assert x.shape[1]==z['pnts'] and np.isfinite(x).all()
 ed=pd.read_csv(f.with_suffix('.tsv'),sep='\t')
 ix=ed.loc[ed.trial_type=='Photo/HV mark','onset'].to_numpy()
 marks=np.array([float(i['latency'])-1 for i in events(z) if str(i['type']).strip()=='Photo/HV mark'])/500
 assert len(marks)==len(ix) and np.allclose(marks,ix,atol=.005),sub
 r={'id':sub,'puntero_distinto':int(not z['data'].startswith(sub+'_'))}
 x-=x.mean(axis=0,keepdims=True)
 for g in np.split(ix,np.where(np.diff(ix)>.25)[0]+1):
  if len(g)<145 or abs((g[-1]-g[0])-10)>.1:continue
  hz=round((len(g)-1)/(g[-1]-g[0]))
  if hz not in [15,20] or 'vis'+str(hz) in r:continue
  i=int(round(500*(g[0]+1)))
  if i+4000>x.shape[1]:continue
  y=x[:,i:i+4000]
  r['vis'+str(hz)]=snr(y,occ,hz)
  r['falso'+str(hz)]=snr(y,occ,35-hz)
  r['fro'+str(hz)]=snr(y,front,hz)
  r['pp'+str(hz)]=np.max(np.ptp(y[occ],axis=1))
  r['ojos'+str(hz)]=int(((ed.onset>g[0])&(ed.onset<g[-1])&ed.trial_type.str.contains('eyes',na=False)).sum())
  r['ini'+str(hz)]=g[0]
 return r
def process(sub):
 a,M=rest(sub);a.update(light(sub));return a,M
if __name__=='__main__':
 t=pd.read_csv(b/'participants.tsv',sep='\t').rename(columns={'participant_id':'id','Age':'edad'})
 assert (b/'participants.tsv').read_bytes()==(b/'photic.tsv').read_bytes()
 t['mujer']=(t.Gender=='F').astype(int)
 with ThreadPoolExecutor(3) as pool:
  result=[]
  for i,q in enumerate(pool.map(process,t.id)):
   result.append(q)
   if (i+1)%15==0:print('Leídos',i+1,flush=True)
 a=t.merge(pd.DataFrame([r for r,M in result]),on='id',validate='1:1')
 for key in ['vis','falso','fro']:a[key]=(a[key+'15']+a[key+'20'])/2
 a['neta']=a.vis-a.falso
 a['musculo']=np.maximum(a.pp15,a.pp20)
 print(a.groupby('Group').agg({'limpias':'min','rapido':'count','vis':'count','puntero_distinto':'sum'}))
 print(a[a.rapido.isna() | a.vis.isna()][['id','epocas','limpias','vis15','vis20']])
 a.to_csv(out/'eeg.csv',index=False)
 np.savez_compressed(out/'alfa.npz',id=t.id.to_numpy(str),electrodos=np.array(elect),wpli2=np.stack([M for r,M in result]))
