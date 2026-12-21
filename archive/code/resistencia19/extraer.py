from cohortes import *
from scipy.sparse import csr_matrix
import re
GEN=read(I/'genes.tsv');NGEN=len(GEN)
folds=list(range(7))
def candidates():
 part=read(R/'particiones.tsv').set_index('id')
 rows=[];mats={}
 for col in CLASSES:
  cov=read(D.parent/'neuronas17/matrices/cobertura.tsv');rr=cov[cov.subclase==col]
  assert rr.id.is_unique and len(rr)>0
  z=np.load(D.parent/'neuronas17/matrices'/(rr.archivo.iloc[0]+'.npz'))['X']
  assert (z.sum(1)==rr.UMI.to_numpy()).all()
  zz=z/(z.sum(axis=1,keepdims=True)+1)*1e6
  mats[col]=(part.loc[rr.id,'fold'].to_numpy(),rr.nuc.to_numpy(),np.sqrt(zz))
 ok=~GEN.simbolo.isin(DROP)&~GEN.simbolo.str.match(r'^MT-|^RP[SL][0-9]|^MALAT1$|^XIST$|^RPS4Y|^UTY$|^KDM5D$|^DDX3Y$|^EIF1AY$|^NEAT1$')&~GEN.simbolo.duplicated(keep=False)
 for f in folds:
  # El conjunto que puntúa y el utilizado para calibrar se quedan fuera del descubrimiento de marcadores.
  means=[]
  for c in CLASSES:
   fg,n,m=mats[c];ind=(fg!=f)&(fg!=(f+1)%7)&(n>=5)
   assert ind.sum()>=12,(c,ind.sum())
   means.append(m[ind].mean(axis=0))
  y=np.stack(means)
  for i,c in enumerate(CLASSES):
   sig=y[i];others=np.delete(y,i,axis=0)
   # priorizar combinación de especificidad y abundancia
   for mode,ref,count in [('general',others.mean(0),42),('vecino',others.max(0),28)]:
    score=(sig-ref)*np.log1p(sig/(ref+1))
    score[~ok.to_numpy()]=-np.inf
    index=np.argsort(-score)[:count]
    for j in index:
     if score[j]>0:rows.append((f,c,mode,j,GEN.simbolo.iat[j],score[j]))
 df=pd.DataFrame(rows,columns=['test','tipo','regla','columna','gen','valor'])
 save(df,'marcadores_aprendidos')
 ex=set(MARKERS)|DROP|set((OTH/'panel_espacial.txt').read_text(encoding='utf-8-sig').split())|set(read(OTH/'origen_genes_tiempo.tsv').simbolo)
 ids=sorted(set(df.columna)|set(GEN.index[GEN.simbolo.isin(ex)]))
 print(df.groupby('test').columna.nunique().to_dict(),'union',len(ids))
 save(GEN.loc[ids].assign(orden=np.arange(len(ids))),'panel')
 return np.array(ids)
def consume():
 ind=candidates()
 lut=np.full(NGEN,-1,dtype=np.int32);lut[ind]=np.arange(len(ind))
 q=pd.read_parquet(DATA/'rna_final.parquet')
 with h5py.File(RNAFILE,'r') as h:
  xx=h['layers/UMIs'];ip=xx['indptr'][:]
  assert len(ip)==len(q)+1
  assert np.array_equal(h['var/index'].asstr()[:],GEN.simbolo.to_numpy())
  n=np.empty(len(q),np.int64);g=np.diff(ip)
  f_ind=DATA/'rna.ind';f_dat=DATA/'rna.val';f_num=DATA/'rna.len.npy'
  counts=np.empty(len(q),np.int32)
  st=time.time()
  with open(f_ind,'wb') as fi,open(f_dat,'wb') as fv:
   for j in range(0,len(q),4096):
    k=min(len(q),j+4096);sl=slice(ip[j],ip[k]);bind=ip[j:k]-ip[j]
    col=lut[xx['indices'].astype('int32')[sl]];values=xx['data'].astype('int32')[sl]
    mask=col>=0
    n[j:k]=np.add.reduceat(values,bind,dtype=np.int64)
    counts[j:k]=np.add.reduceat(mask,bind,dtype=np.int32)
    col[mask].astype('int16').tofile(fi)
    assert values.max()<65535 and values.min()>0
    values[mask].astype('uint16').tofile(fv)
    if j%81920==0:print('RNA',j,k,int(time.time()-st),fi.tell())
  print('coinciden UMI',np.mean(n==q.n),'genes',np.mean(g==q.g))
  np.save(f_num,counts)
  np.savez(DATA/'rna_qc.npz',n=n,g=g)
  assert f_dat.stat().st_size==f_ind.stat().st_size==2*counts.sum()
  print('total',counts.sum(),time.time()-st)
def getx():
 cnt=np.load(DATA/'rna.len.npy')
 ix=np.memmap(DATA/'rna.ind',mode='r',dtype='int16')
 val=np.memmap(DATA/'rna.val',mode='r',dtype='uint16')
 assert cnt.sum()<2**31
 return csr_matrix((val,ix.astype(np.int32),np.r_[0,np.cumsum(cnt,dtype=np.int32)]),shape=(len(cnt),len(read(R/'panel.tsv'))))
if __name__=='__main__':consume()
