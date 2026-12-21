from comun import *
from programas import *
import pyarrow as pa,pyarrow.compute as pc
RNAFILE=DATA.parent/'resiliencia_20261216/regiones/SEAAD_MTG_RNAseq_final-nuclei.2026-06-22.h5ad'
def link(keys,base):
 return pc.index_in(pa.array(keys,type=pa.string()),value_set=pa.array(base,type=pa.string())).fill_null(-1).to_numpy()
def make():
 a=pd.read_parquet(DATA/'atac.parquet')
 r=pd.read_parquet(DATA/'rna.parquet')
 for t in (a,r):
  assert set(t.use)=={'True','False'};t['ok']=t.use.eq('True');t['multi']=t.method.eq('10xMulti')
  assert t.loc[t.ok,'sub'].isin(CLASSES).all()
 v=a[a.multi].copy();w=r[r.multi].copy()
 ix=link(v.key,w.key);assert (ix>=0).all() and len(np.unique(ix))==len(v)==len(w)
 w=w.iloc[ix].copy()
 assert np.array_equal(v.key.values,w.key.values) and np.array_equal(v.id.values,w.id.values)
 d=pd.DataFrame({'aidx':v.index,'ridx':w.index})
 for key in ['ok','sub','sup','cls','n','g','db','mito','lib','id','key','severe','peaks','frag','nuc']:
  if key in ['ok','sub','sup','cls','lib']:
   d['a'+key]=v[key].values;d['r'+key]=w[key].values
  elif key in w:d[key]=w[key].values
  else:d[key]=v[key].values
 print('nucleos y personas',len(d),d.id.nunique(),'desac', (d.aok&d.rok&d.asub.ne(d['rsub'])).sum(),'misma biblioteca',(d.alib==d.rlib).sum())
 print(d.groupby(['aok','rok'])[['n','g','db','peaks','frag','nuc','mito']].median().round(4))
 print('por etiqueta',d[d.aok].groupby(['asub','rok']).size().unstack().to_string())
 print('rna no disponible',d['rsub'].isna().sum(),'atac si', (d['rsub'].isna()&d.aok).sum())
 g=d.groupby(['id','aok','rok']).size().rename('n').reset_index()
 save(g,'parejas')
 with h5py.File(RNAFILE) as h:
  idx=link(h['obs/exp_component_name'].asstr()[:],r.key)
  assert len(np.unique(idx))==len(idx)==r.ok.sum() and (idx>=0).all() and r.ok.to_numpy()[idx].all()
  print('orden',np.array_equal(idx,r.index[r.ok]),'genes',np.array_equal(h['var/index'].asstr()[:],read(I/'genes.tsv').simbolo.to_numpy()))
 r['fila']=-1;r.loc[idx,'fila']=np.arange(len(idx))
 d['rf']=r.fila.to_numpy()[d.ridx]
 assert np.array_equal(d.rok,d.rf>=0)
 # Asignar 7 grupos (4 con multioma y 8 sin él por grupo) por carga global, al azar para los empates.
 rng=np.random.default_rng(20261219)
 part=P[['adnc','elegible']].copy();part['multi']=part.index.isin(v.id);part['orden']=rng.random(len(part));part['fold']=-1
 for b,x in part.groupby('multi'):
  ii=x.sort_values(['adnc','orden']).index
  order=np.concatenate([rng.permutation(7) for _ in range(len(x)//7)])
  part.loc[ii,'fold']=order
 assert part.groupby('fold').size().eq(12).all()
 print('subgrupos',P.loc[part.index[part.multi],['adnc','elegible']].value_counts().to_dict())
 save(part.reset_index(),'particiones')
 for j in (r,a,d):j['fold']=j.id.map(part.fold).astype(np.int8)
 for j,name in [(r,'rna'),(a,'atac'),(d,'pares')]:
  if 'key' in j:j=j.drop(columns='key')
  j.to_parquet(DATA/(name+'_orden.parquet'),index=False)
 r.iloc[idx].drop(columns='key').to_parquet(DATA/'rna_final.parquet',index=False)
 print('OK')
if __name__=='__main__':make()
