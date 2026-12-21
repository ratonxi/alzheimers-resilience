"""Independent raw-NWB event reader. Local public data only. No project imports."""
from pathlib import Path
import numpy as np
import h5py,csv,json,hashlib,itertools,argparse
def input_files(folder):
 tags={}
 for p in sorted(folder.glob('sub-*_ses-OF-*_behavior+image+ophys.nwb')):
  ref=json.loads(p.with_name(p.name+'.meta.json').read_bytes())['digest']['dandi:sha2-256']
  with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==ref
  with h5py.File(p,'r') as h:
   subj=h['general/subject/subject_id'][()].decode()
   session=h['general/session_id'][()].decode()
   s=int(session[-1])
   assert session==f'OF_{subj}_S{s}' and s in (1,2,3) and (subj,s) not in tags
   tags[subj,s]=p
 ids=sorted({i for i,j in tags})
 assert len(tags)==63 and len(ids)==21
 return {i:[tags[i,j] for j in (1,2,3)] for i in ids}
def read0(p):
 with h5py.File(p,'r') as h:
  seg=h['processing/ophys/ImageSegmentation/PlaneSegmentation']
  ids=seg['global_cell_id'][:]
  accept=set(np.nonzero(seg['accepted'][:])[0])
  tab=h['processing/ophys/Fluorescence/events']
  fs=tab['timestamps'][:]
  assert np.all(np.diff(fs)>0)
  pt=h['processing/behavior/Position/xy/timestamps'][:]
  live=(fs>=pt[0])&(fs<=pt[-1]);duration=live.sum()*np.median(np.diff(fs))
  assert np.allclose(live,np.logical_and(fs>=pt.min(),fs<=pt.max()))
  raw=tab['data'][:];idx=tab['rois'][:];assert len(set(idx.tolist()))==len(idx)
  assert accept.issubset(set(idx.tolist()))
  events={ids[k]:fs[live&(raw[:,j]!=0)] for j,k in enumerate(idx) if k in accept}
  cells=sorted(events)
  assert len(cells)==len(accept) and all(cells)
  # Histograma de segundos completos y parciales. La columna 0 es el recuento en [0,1).
  s=np.floor(fs[-1]).astype(int)
  groups=[events[k] for k in cells]
  hist=np.stack([np.bincount(np.floor(t).astype(int),minlength=s+1)[:s] for t in groups])
  sums=np.c_[np.zeros(len(groups),dtype=int),np.cumsum(hist,axis=1)]
  return cells,np.array([len(t) for t in groups]),duration,sums,s,fs[-1]
def write(dst,records):
 with dst.open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=records[0].keys(),delimiter='\t',lineterminator='\n')
  w.writeheader();w.writerows(records)
def fraction(lo,hi,zero):
 # El denominador y las apariciones no detectadas durante toda S1 aumentan en 1 al elegir un nuevo caso oculto.
 # Con ventana final fija, la fracción se minimiza para el menor número de apariciones y se maximiza para el mayor.
 part=[]
 for k,v in enumerate([lo,hi]):
  best=np.argmin if k==0 else np.argmax
  frac=0.5
  for _ in range(100):
   u=sum(int(x[best((1-frac)*x-z)]) for x,z in zip(v,zero))
   h=sum(int(z[best((1-frac)*x-z)]) for x,z in zip(v,zero))
   if u==0:
    # Si todos admiten cero, elegir al menos una pareja de ventanas con denominador positivo.
    pairs=[((1-frac)*r-w,int(r),int(w)) for a,z in zip(v,zero) for r,w in zip(a,z) if r>0]
    if not pairs:return None
    _,u,h=(min if not k else max)(pairs)
   t=(u-h)/u
   if abs(frac-t)<1.e-14:break
   frac=t
  assert abs(frac-t)<1.e-14
  part.append(dict(total=u,previas=u-h,fraccion=t))
 return part
def windows(v,w):
 *_,h,s,stop=v
 assert s>=w
 return (h[:,w:]-h[:,:-w])>0
def run(folder,out):
 out.mkdir(parents=True,exist_ok=True)
 files=input_files(folder)
 durations=[30,60,90,120,180,300,450,600]
 rec=[];allp=[];ac=[];meta=[];cross=[];picked={}
 pairs=list(itertools.permutations(range(3),2))
 for animal,ps in files.items():
  v=list(map(read0,ps));assert v[0][0]==v[1][0]==v[2][0]
  K=len(v[0][0])
  n=np.stack([y[1] for y in v]);rates=np.stack([y[1]/y[2] for y in v])
  a,b,c=rates
  dip=(a>=2*b)&(c>=2*b)&(a*c>0);ten=dip&(n[0]>=10)&(n[2]>=10)
  rec.append(dict(raton=animal,n=K,caen=int(((a>0)&(a>=2*b)).sum()),valle=int(dip.sum()),valle10=int(ten.sum()),cero=int((dip&(b==0)).sum()),cero10=int((ten&(b==0)).sum())))
  for w in durations:
   present=[windows(y,w) for y in v]
   for j,q in enumerate(present):
    none=n[j]==0
    sf=(1-w/v[j][-1])**n[j]
    ac.append(dict(raton=animal,ses=j+1,segundos=w,n=K,inicial=int(q[:,0].sum()),activas=int((~none).sum()),promedio=q.sum(0).mean(),minimo=int(q.sum(0).min()),maximo=int(q.sum(0).max()),uniforme=float(np.sum(1.-sf))))
   for i,j in pairs:
    x,y=present[i],present[j]
    par=10*(i+1)+(j+1)
    g=~x[:,0]&y[:,0];nil=n[i]==0
    r=dict(raton=animal,par=par,segundos=w,n=K,nuevas=int(g.sum()),ocultas=int((g&~nil).sum()),sin_evento_todo=int((g&nil).sum()),
     ambas=int((x[:,0]&y[:,0]).sum()),ninguna=int((~x[:,0]&~y[:,0]).sum()),perdidas=int((x[:,0]&~y[:,0]).sum()),
     solo_final_largas=int((nil&(n[j]>0)).sum()),espera=float(np.dot((~x).mean(1),y.mean(1))),ocultas_espera=float(np.sum((~x).mean(1)*y.mean(1)*~nil)))
    assert r['nuevas']+r['ambas']+r['ninguna']+r['perdidas']==K
    allp.append(r)
    if w!=180:continue
    z=(~x).T.astype(np.float32)@y.astype(np.float32)
    assert (z==np.rint(z)).all() and int(z[0,0])==r['nuevas'] and abs(z.mean(dtype=float)-r['espera'])<1e-8
    zero=y[nil].sum(0)
    lo=z.min(0).astype(int);hi=z.max(0).astype(int)
    assert (lo>=zero).all()
    picked.setdefault(par,[]).append((lo,hi,zero))
    cross.append(dict(raton=animal,par=par,pairs=z.size,ini=x.shape[1],fin=y.shape[1],minimas=int(lo.min()),maximas=int(hi.max()),
       ocultas_min=int((lo-zero).min()),ocultas_max=int((hi-zero).max()),ausente_min=int(zero.min()),ausente_max=int(zero.max())))
 for par,seq in picked.items():
  lower,higher=fraction(*list(zip(*seq)))
  meta.append(dict(par=par,n_min=lower['total'],prev_min=lower['previas'],pct_min=100*lower['fraccion'],n_max=higher['total'],prev_max=higher['previas'],pct_max=100*higher['fraccion']))
 for name,d in [('recuento',rec),('pares',allp),('duracion',ac),('extremos',cross),('cotas',meta)]:write(out/('ca1_ventana_'+name+'.tsv'),d)
 print('Total', {k:sum(r[k] for r in rec) for k in rec[0] if k!='raton'})
 print('Segundos 180, días 1-3', {k:sum(r[k] for r in allp if r['par']==13 and r['segundos']==180) for k in ['nuevas','ocultas','sin_evento_todo','solo_final_largas','espera','ocultas_espera']})
 print([a for a in meta if a['par']==13])
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('folder',type=Path);p.add_argument('out',type=Path)
 opt=p.parse_args()
 run(opt.folder,opt.out)
