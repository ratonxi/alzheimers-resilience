"""Lectura directa de los canales de marcaje tras el reconocimiento sin grupos.
Sin reordenar canales, sin extrapolar etiquetas entre adquisiciones, sin rellenar ausencias."""
from vf_raw_comprobar import tables,reporters,opentfraw,TRACK
from vf_msf_comparar import *
def selected(root):
 p=sorted((root/'comparacion').glob('*.parquet'))
 assert len(p)==36
 a=pd.concat([pd.read_parquet(f)for f in p],ignore_index=True)
 mask=a.sim.ge(.70)&(a.sim-a.otra).ge(.10)&a.desvio.eq(0.)&a.traslado.eq(0.)
 t=a[mask].sort_values(['run','scan']).reset_index(drop=True)
 assert not t.duplicated(['run','scan']).any() and len(t)==7664
 return t
def heights(t,root,plan):
 h=np.zeros((len(t),18))
 out=root/'altura_busqueda'
 out.mkdir(exist_ok=True)
 for (k,name),v in t.groupby(['lote','run']):
  assert name in plan['TMT%02d'%k]
  path=out/(name+'.npz')
  centers=pd.read_csv(root/f'msf{k}'/'masas.tsv',sep='\t').masa_mediana.values
  assert np.all(np.diff(centers)>0)and np.array_equal(centers.round().astype(int),[int(j[:3])for j in CHANNELS])
  if not path.exists():
   fh=opentfraw.RawFile(str(root/'raw'/(name+'.raw')))
   y=np.array([reporters(fh,s,centers)[0]for s in v.scan])
   tmp=path.with_suffix('.tmp.npz')
   np.savez_compressed(tmp,canales=y,scan=v.scan.to_numpy());tmp.replace(path)
  with np.load(path,allow_pickle=False)as data:
   assert np.array_equal(data['scan'],v.scan.values)
   h[v.index]=data['canales']
  print(name,len(v),flush=True)
 assert np.isfinite(h).all()and h.max()>0
 return h
def sets(m):
 ix=m.set_index('canal0').assign(posicion=m.index.values).posicion
 q={k:ix.loc[['TMT%02d_'%k+s for s in CHANNELS[:-1]]].to_numpy()for k in range(1,7)}
 assert np.array_equal(np.sort(np.concatenate(list(q.values()))),np.arange(102))
 return q
def data(t,h,groups,lim=.70,refs=2,require_all=False):
 rows=[];obs=[]
 for k,ix in groups.items():
  ok=t.lote.eq(k)&t.sim.ge(lim)
  if refs==2:ok=ok&t.otra_ref.ge(lim)
  if require_all:ok=ok&(h>0).all(axis=1)
  a=h[ok]
  with np.errstate(divide='ignore',invalid='ignore'):
   b=np.where(a>0,np.log2(a),np.nan)
  y=pd.DataFrame(b[:,:17]-b[:,17:],index=t.loc[ok,'fila'].to_numpy(int),columns=ix)
  agg=y.groupby(level=0)
  rows.append(agg.median().T)
  obs.append(agg.count().T)
 v=pd.concat(rows).sort_index()
 n=pd.concat(obs).sort_index()
 assert v.index.equals(pd.RangeIndex(102))
 return v,n
def first(root,src):
 m,x,f,a,b=loadq(src)
 plan=assignments(src[0],m)
 t=selected(root);h=heights(t,root,plan)
 groups=sets(m)
 return m,x,f,t,h,groups
if __name__=='__main__':
 from origenes import C,F,A,R
 m,x,f,t,h,groups=first(C/'msf_21323',[F,A/'literatura'])
 for lim,refs in [(.70,2),(.80,2),(.90,2),(.70,1)]:
  v,n=data(t,h,groups,lim,refs)
  print(lim,refs,f.loc[v.columns[v.notna().all()],'gen'].value_counts().to_dict(),flush=True)
