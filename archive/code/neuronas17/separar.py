"""Reagrupar las bibliotecas 10Xv3.1 del giro temporal medio. No utiliza datos de cognición."""
from pathlib import Path
import numpy as np,pandas as pd,sys
D=Path(__file__).parent.resolve()
B=D.parent/'datos16'
sys.path.insert(0,str(B/'vendor'))
import h5py
O=D/'matrices';O.mkdir(exist_ok=True)
def extract(file,t):
 t=t.sort_values('fila_0')
 name=Path(file).stem
 ids,ii=np.unique(t.id,return_inverse=True)
 x=np.zeros((len(ids),36601),dtype='uint64');reject=np.zeros_like(x)
 with h5py.File(B/'sea/pseudobulk'/file,rdcc_nbytes=64*1024**2) as f:
  assert np.array_equal(f['var/index'].asstr()[:],genes.simbolo)
  a=f['X']
  lib=t.fila_0.to_numpy()
  mask=t.experiment_component_failed.to_numpy()
  for i in np.unique(lib//256):
   block=a[i*256:(i+1)*256]
   keep=np.flatnonzero(lib//256==i)
   y=block[lib[keep]-i*256].astype('uint64')
   assert np.array_equal(y.sum(axis=1),t.suma_X.to_numpy()[keep])
   for v,j in enumerate(keep):
    x[ii[j]]+=y[v]
    if mask[j]:reject[ii[j]]+=y[v]
 tab=t.groupby('id').agg(UMI=('suma_X','sum'),nuc=('Number of nuclei','sum'),bibliotecas=('library_prep','nunique'),fallo=('experiment_component_failed','any'),subclase=('Subclass','first'),clase=('Class','first')).reset_index()
 assert np.array_equal(tab.id,ids) and np.array_equal(x.sum(axis=1),tab.UMI)
 good=t[~t.experiment_component_failed].groupby('id')['Number of nuclei'].sum()
 tab['nuc_ok']=tab.id.map(good).fillna(0).astype(int)
 tab['archivo']=name
 cc=t.pivot_table(index='id',columns='Supertype',values='Number of nuclei',aggfunc='sum',fill_value=0).reindex(ids)
 assert np.array_equal(cc.sum(axis=1),tab.nuc)
 cc.to_csv(O/(name+'_tipos.tsv'),sep='\t')
 tab.to_csv(O/(name+'.tsv'),sep='\t',index=False)
 assert (x>=reject).all() and x.max()<2**32
 np.savez_compressed(O/(name+'.npz'),X=x.astype('uint32'),excluir=reject.astype('uint32'))
 print(name,len(tab),int(tab.nuc.sum()),int(tab.fallo.sum()),flush=True)
 return tab
if __name__=='__main__':
 genes=pd.read_csv(B/'integrado/genes.tsv',sep='\t',keep_default_na=False)
 t=pd.read_csv(B/'integrado/indice_bibliotecas.tsv.gz',sep='\t')
 t=t[(t['Brain Region']=='MTG')&(t.method=='10Xv3.1')]
 groups=sorted(t.groupby('archivo'),key=lambda p:({'L23-IT.h5ad':0,'Sst.h5ad':1,'Pvalb.h5ad':2,'L4-IT.h5ad':3}.get(p[0],5),p[0]))
 meta=pd.concat([extract(file,z) for file,z in groups],ignore_index=True)
 assert not meta.duplicated(['id','archivo']).any()
 meta.to_csv(O/'cobertura.tsv',sep='\t',index=False)
 print('OK',meta.archivo.nunique(),meta.id.nunique())
