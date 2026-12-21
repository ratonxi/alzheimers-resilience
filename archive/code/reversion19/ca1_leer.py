"""Lectura verificable. Solo datos del experimento animal de Plusnin et al. (2026)."""
import h5py
import datetime as dt
import numpy as np
import pandas as pd
from dandi47 import CACHE,sublist,load47,Path
import re
def txt(h,k):
 p=h[k][()]
 return p.decode() if isinstance(p,bytes) else str(p)
def tiempo(b):
 if 'timestamps' in b:return b['timestamps'][:]
 t=b['starting_time']
 return np.arange(b['data'].shape[0])/t.attrs['rate']+t[()]
def ficha(h):
 p,animal,e=txt(h,'general/session_id').split('_')
 f=dt.datetime.fromisoformat(txt(h,'session_start_time'))
 nacimiento=dt.datetime.fromisoformat(txt(h,'general/subject/date_of_birth'))
 assert animal==txt(h,'general/subject/subject_id')
 geno=txt(h,'general/subject/genotype')
 drug=txt(h,'general/subject/description').split(': ')[1].split(';')[0]
 sex=txt(h,'general/subject/sex')
 assert geno in ['5xFAD hemizygous','wild type'] and drug in ['MK-801','saline'],(geno,drug)
 return dict(raton=animal,tarea=p,ses=int(e[1]),ad=int(geno.startswith('5x')),mk=int(drug.startswith('MK')),fem=int(sex=='F'),edad=(f.date()-nacimiento.date()).days,dia=(f.date()-dt.date(2024,1,1)).days,hora=f.hour+f.minute/60.)
def catalogo(group='OF',verify=True,partial=False):
 ps=sublist(group);rows=[]
 for a in ps:
  path=CACHE/Path(a['path']).name
  if partial and not path.exists():continue
  if verify:load47(a)
  with h5py.File(path,'r') as h:
   m=ficha(h)
   seg=h['processing/ophys/ImageSegmentation/PlaneSegmentation']
   m.update(path=path,aceptadas=seg['accepted'][:].sum(),id_validas=np.sum(seg['global_cell_id'][:]!=b''),componentes=len(seg['id']))
   rows.append(m)
 d=pd.DataFrame(rows).sort_values(['raton','ses']).reset_index(drop=True)
 assert not d.duplicated(['raton','ses']).any()
 assert d.groupby('raton')[['ad','mk','fem']].nunique().eq(1).all().all()
 return d
def geom_of(b):
 g=b['arena_geometry']
 assert g['element'][0]==b'Arena' and g['geometry'][0]==b'Circle'
 sc=np.array(re.findall(r'([\d.]+) px per cm along x, ([\d.]+) px per cm',g.attrs['description'])[0],float)
 ends=np.array([np.percentile(g[k][:int(g[k+'_index'][0])],[0,100]) for k in ['x_px','y_px']])/sc[:,None]
 return ends.mean(1),(ends[:,1]-ends[:,0])/2
def roi(h):
 p=h['processing/ophys'];s=p['ImageSegmentation/PlaneSegmentation'];e=p['Fluorescence/events']
 idx=e['rois'][:];assert len(np.unique(idx))==len(idx)
 assert idx.min()>=0 and idx.max()<len(s['id']) and np.array_equal(s['id'][:],np.arange(len(s['id'])))
 t=tiempo(e);assert np.all(np.diff(t)>0)
 raw=e['data'][:];assert np.isfinite(raw).all() and raw.shape==(len(t),len(idx))
 # Definición de evento en NWB. Las filas no incluidas carecen de detecciones.
 assert 'non-zero' in e.attrs['description']
 events=np.zeros((len(t),len(s['id'])),bool);events[:,idx]=raw!=0
 mask=s['accepted'][:];label=s['global_cell_id'][:].astype('U')
 assert mask.dtype.kind=='b' and not np.any((label!='')&~mask)
 assert len(set(label[label!='']))==np.sum(label!='')
 q={k:s[k][:] for k in ['snr','event_snr','ml_keep_probability','center_x','center_y','area','merge','cnmf_component_idx','id'] if k in s}
 q['sin_fila']=~np.isin(s['id'][:],idx)
 return t,events,mask,label,q
def interp(t,b,k,angle=False):
 x=b[k];s=tiempo(x);y=x['data'][:]
 assert (np.diff(s)>0).all() and len(s)==len(y)
 if y.ndim>1:return np.array([np.interp(t,s,col) for col in y.T]).T
 if angle:return np.arctan2(np.interp(t,s,np.sin(y)),np.interp(t,s,np.cos(y)))
 return np.interp(t,s,y)
def sesion(h):
 m=ficha(h);b=h['processing/behavior']
 t,events,mask,label,q=roi(h)
 xy=interp(t,b,'Position/xy')
 fot=tiempo(b['Position/xy'])
 ans=dict(t=t,events=events,mask=mask,label=label,xy=xy,dentro=(t>=fot[0])&(t<=fot[-1]),**q)
 if m['tarea']=='OF':
  cen,r=geom_of(b)
  ans.update(centro=cen,radio=r,speed=interp(t,b,'BehavioralTimeSeries/speed'),
     head=interp(t,b,'BehavioralTimeSeries/headdirection',True),body=interp(t,b,'BehavioralTimeSeries/bodydirection',True))
  # Posición cruda y calidad de pose solo para sensibilidad.
  ans.update(pose=interp(t,b,'PoseEstimation/bodycenter'))
  z=b['PoseEstimation/bodycenter']
  ans.update(conf=np.interp(t,tiempo(z),z['confidence'][:]))
  assert np.all(mask==(label!=''))
 elif m['tarea']=='CPFE':
  ans.update(motion=interp(t,b,'BehavioralTimeSeries/motion_index'))
  f=b['freezing'];start=f['start_time'][:];end=f['stop_time'][:]
  assert np.all(end>start) and np.all(end[:-1]<=start[1:])
  ans.update(freeze=(np.searchsorted(start,t,'right')>np.searchsorted(end,t,'right')),episodios=np.c_[start,end])
 return ans
def construir(group='OF',verify=True):
 d=catalogo(group,verify)
 for row in d.itertuples():
  dest=row.path.with_suffix('.trazas.npz')
  with h5py.File(row.path,'r') as h:
   a=sesion(h)
  tmp=dest.with_suffix('.temp.npz')
  np.savez(tmp,**a);tmp.replace(dest)
 return d
def leer(path):
 with np.load(Path(path).with_suffix('.trazas.npz'),allow_pickle=False) as src:
  return {k:src[k] for k in src.files}
if __name__=='__main__':
 import sys
 for p in (sys.argv[1:] or ['OF']):
  d=construir(p)
  print(p,len(d),d.aceptadas.sum(),d.id_validas.sum())
  print(d.query("ses==1").groupby(['ad','mk']).agg(n=('ses','size'),hembras=('fem','sum'),edad=('edad','mean'),dia=('dia','mean'),hora=('hora','mean'),roi=('aceptadas','median')))
