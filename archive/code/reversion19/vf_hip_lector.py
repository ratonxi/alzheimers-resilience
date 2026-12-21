"""Importador de núcleos del hipocampo de ratón, GSE143758."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import sparse
import hashlib,gzip,os
from python_calamine import CalamineWorkbook
def sha(f):
 with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
MATRIX='GSE143758_Admouse_Hippocampus_7m_AllNuclei_UMIcounts.txt.gz'
BOOK='PMC9262034__NIHMS1578105-supplement-1578105_Sup_Tables.xlsx'
def card(src):
 q=CalamineWorkbook.from_path(str(src)).get_sheet_by_index(0).to_python()
 t=pd.DataFrame([x[:10]for x in q[8:] if x[10] is True],columns=['animal','muestra','raton','mes','estado','sexo','zona','metodo','biblio','placa'])
 assert t.shape==(10,10)and t.animal.nunique()==8 and t.animal.eq(t.raton).all() and (t.mes==7).all()and t.estado.value_counts().to_dict()=={'WT':5,'5xFAD':5}
 assert t.groupby('animal').estado.nunique().max()==1 and t.groupby('animal').metodo.nunique().max()==1
 return t.set_index('muestra')
def raw(source,cache):
 cache=cache/'habib_vf';cache.mkdir(parents=True,exist_ok=True)
 code=sha(source/MATRIX)[:17]
 files=[cache/(code+'.'+k) for k in ['npy.npz','csr.npz']]
 if not all(p.exists()for p in files):
  names=[];indices=[];values=[];ptr=[0]
  with gzip.open(source/MATRIX,'rb')as f:
   cells=f.readline().decode().strip().replace('"','').split('\t')
   assert len(cells)==len(set(cells))==55367,len(cells)
   for i,line in enumerate(f):
    gene,s=line.rstrip(b'\r\n').split(b'\t',1)
    names.append(gene.decode().strip('"'))
    if i%5000==0:print(i,len(cells),ptr[-1],flush=True)
    y=np.fromstring(s,dtype=np.int32,sep='\t')
    assert len(y)==len(cells)and y.min()>=0 and y.max()<=65535
    nz=np.flatnonzero(y).astype(np.int32)
    indices.append(nz);values.append(y[nz].astype(np.uint16));ptr.append(ptr[-1]+len(nz))
   assert len(names)>18000
  m=sparse.csr_matrix((np.concatenate(values),np.concatenate(indices),np.array(ptr)),shape=(len(names),len(cells)))
  del values,indices
  np.savez(files[0],cells=cells,gene=names)
  sparse.save_npz(files[1],m,compressed=False)
 else:
  z=np.load(files[0]);cells=z['cells'];names=z['gene'];m=sparse.load_npz(files[1])
 s=card(source/BOOK)
 df=pd.DataFrame(dict(muestra=[q.rsplit('_',1)[0].split('_',1)[1]for q in cells]))
 df=df.join(s,on='muestra',validate='m:1')
 assert not df.animal.isna().any()
 df.animal=df.animal.astype(int)
 df['total']=np.asarray(m.sum(axis=0,dtype=np.int64)).ravel()
 df['ng']=m.getnnz(axis=0)
 return df,pd.Index(names).str.upper(),m
if __name__=='__main__':
 from origenes import C,F
 t,g,x=raw(F,C)
 print(x.shape,x.nnz,g.nunique(),int(x.max()),flush=True)
 print(t.groupby(['metodo','estado'])[['total','ng']].median())
