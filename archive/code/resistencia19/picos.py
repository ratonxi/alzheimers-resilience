from aprendizaje import *
from cohortes import link
import gc
AT=DATA/files['ATAC']
NF=7;NREP=3;NP=218882;WIDTH=NREP*2*NC
def locations(h):
 names=h['var/_index'].asstr()[:]
 assert len(names)==NP
 a=pd.Series(names).str.extract(r'^chr([0-9XYM]+):([0-9]+)-([0-9]+)$')
 valid=pd.to_numeric(a[0],errors='coerce').between(1,22)
 p=pd.DataFrame({'indice':np.arange(NP),'chrom':'chr'+a[0],'pos':((pd.to_numeric(a[1])+pd.to_numeric(a[2]))*.5).fillna(-1).astype(int),'name':names,'val':valid,'par':pd.to_numeric(a[0],errors='coerce').fillna(-1).astype(int)%2})
 pos=pd.read_parquet(DATA/'hg38.parquet')
 for row in pos[pos.gen.isin(DROP)].itertuples():
  p.loc[(p.chrom==row.chrom)&p.pos.between(row.start-50000,row.end+50000),'val']=False
 p.to_parquet(DATA/'lugares.parquet',index=False)
 print('picos',len(names),'aptos',p.val.sum(),'genes acotados',pos.gen.isin(DROP).sum())
 return p
def count_groups():
 meta=pd.read_parquet(DATA/'atac_orden.parquet')
 # No se presupone que los CSV y h5ad compartan el orden. Las etiquetas guardadas en el h5ad tampoco se usan como predictores.
 with h5py.File(AT,'r',rdcc_nbytes=32*1024**2) as h:
  locations(h)
  keys=pd.read_parquet(DATA/'atac.parquet',columns=['key']).key
  obs=h['obs'];allkeys=obs[obs.attrs['_index']].asstr()[:]
  if np.array_equal(keys.to_numpy(),allkeys):order=np.arange(len(keys))
  else:order=link(allkeys,keys)
  assert len(order)==len(meta)==len(np.unique(order)) and (order>=0).all()
  np.save(DATA/'orden_ATAC.npy',order)
  g=h['X'];indptr=g['indptr'][:];nb=np.diff(indptr)
  y=encode(meta['sub'])[order];fg=meta.fold.to_numpy(dtype=np.int32)[order];paired=meta.multi.to_numpy()[order]
  assert len(indptr)==len(order)+1
  assert np.array_equal(meta.ok.to_numpy()[order],y>=0)
  meta['leidos']=nb[np.argsort(order)]
  meta.to_parquet(DATA/'atac_deep.parquet',index=False)
  print('picos por celula',np.quantile(nb,[0,.1,.5,.9,1]),'coincidencia',np.mean(meta.leidos==meta.peaks),'orden',np.mean(order==np.arange(len(order))))
  prof=np.zeros((NF,NC,NP),np.float32)
  nn=np.zeros((NF,NC),np.int64)
  tm=time.time();done=0
  b=g['indices']
  # Guardar los índices sin compresión como diferencias de 16 bits sería sensible a intervalos. Se leen del fuente dos veces.
  for i0 in range(0,len(order),3072):
   i1=min(i0+3072,len(order));idx=np.arange(i0,i1)
   ok=(y[idx]>=0)&~paired[idx]
   if not ok.any():continue
   ix=b[indptr[i0]:indptr[i1]]
   if done<3:
    for l in range(0,i1-i0,21):
     a=indptr[i0+l]-indptr[i0];v=ix[a:a+nb[i0+l]]
     assert len(np.unique(v))==nb[i0+l]
   done+=1
   X=sparse.csr_matrix((np.ones(len(ix),np.float32),ix,(indptr[i0:i1+1]-indptr[i0]).astype('int32')),shape=(len(idx),NP))
   key=fg[idx][ok]*NC+y[idx][ok]
   uk,inv=np.unique(key,return_inverse=True)
   W=sparse.csr_matrix(((1.e4/np.maximum(nb[idx][ok],1000)).astype('float32'),(inv,np.where(ok)[0])),shape=(len(uk),len(idx)))
   add=(W@X).toarray()
   prof.reshape(-1,NP)[uk]+=add
   nn.ravel()[uk]+=np.bincount(inv,minlength=len(uk))
   del X,ix,add
   if done%15==1:print('descubrimiento',i1,int(time.time()-tm))
  assert nn.sum()==682261
  np.savez(DATA/'atac_cuenta.npz',p=prof,n=nn)
  print('lectura completa en s',int(time.time()-tm))
def markers():
 dat=np.load(DATA/'atac_cuenta.npz')
 prof=dat['p'];nn=dat['n']
 pos=pd.read_parquet(DATA/'lugares.parquet')
 banks=[];details=[];size=[]
 for f in range(NF):
  # En cada vuelta, cuatro grupos para los picos, uno para el estimador, uno para calibrar y uno para prueba.
  train=np.array([j not in (f,(f+1)%NF,(f+2)%NF) for j in range(NF)])
  ns=nn[train].sum(axis=0)
  p=prof[train].sum(axis=0)/(ns[:,None]+.01)
  assert np.min(ns)>20
  rows=[];cols=[]
  for k,ct in enumerate(CLASSES):
   sig=p[k]
   others=np.delete(p,k,axis=0)
   ref=others.mean(axis=0)
   # Informatividad global frente a otras clases y frente a la más parecida, con estabilización para las raras.
   shrink=p.mean(axis=0)
   robust=(p*ns[:,None]+150*shrink)/(ns[:,None]+150)
   top=np.delete(robust,k,axis=0).max(axis=0)
   ss=robust[k]
   scores=[(ss-ref)/np.sqrt(.016+ref+.25*ss),(ss-top)/np.sqrt(.012+top+.15*ss),(ss-ref)/(.03+ref)]
   for parity in [0,1]:
    valid=pos.val.to_numpy()&(pos.par.to_numpy()==parity)&(ss>.012)
    for r,sc in enumerate(scores):
     z=np.where(valid,sc,-np.inf)
     sub=np.argsort(-z)[:[220,100,170][r]]
     sub=sub[z[sub]>0]
     rows.extend(sub);cols.extend([parity*NREP*NC+r*NC+k]*len(sub))
     size.append((f,ct,parity,r,len(sub)))
     for j in sub[:10]:details.append((f,ct,parity,r,j,pos.name.iat[j],sc[j]))
  A=sparse.csr_matrix((np.ones(len(rows),np.float32),(rows,cols)),shape=(NP,WIDTH))
  banks.append(A)
  sparse.save_npz(DATA/f'banco_{f}.npz',A)
 save(pd.DataFrame(details,columns=['test','tipo','paridad','criterio','ind','pico','puntaje']),'picos_guia')
 save(pd.DataFrame(size,columns=['test','tipo','paridad','criterio','n']),'picos_n')
 return banks
def project(banks):
 meta=pd.read_parquet(DATA/'atac_deep.parquet');num=len(meta)
 order=np.load(DATA/'orden_ATAC.npy')
 flds=meta.fold.to_numpy()[order];paired=meta.multi.to_numpy()[order];ok=meta.ok.to_numpy()[order]
 # El código k=0 de cada núcleo es su proyección para test. k=1 calibración, k=2 entrenamiento.
 out=np.zeros((3,num,WIDTH),np.uint16)
 def saveblock(f,which,idx,mat):
  arr=(mat@banks[f]).toarray()
  out[which,order[idx]]=arr.astype('uint16')
 with h5py.File(AT,'r',rdcc_nbytes=32*1024**2) as h:
  g=h['X'];ptr=g['indptr'][:];b=g['indices']
  t0=time.time();n=0
  for i in range(0,num,3072):
   j=min(i+3072,num);inds=np.arange(i,j);ix=b[ptr[i]:ptr[j]]
   M=sparse.csr_matrix((np.ones(len(ix),np.float32),ix,(ptr[i:j+1]-ptr[i]).astype('int32')),shape=(j-i,NP))
   # Evitar copias si el bloque completo es de la misma persona.
   for f in np.unique(flds[inds]):
    t=flds[inds]==f;st=inds[t]
    a=M if t.all() else M[t]
    saveblock(f,0,st,a)
    b0=~paired[st]&ok[st]
    if b0.any():
     c=a if b0.all() else a[b0]
     saveblock((int(f)-1)%NF,1,st[b0],c)
     saveblock((int(f)-2)%NF,2,st[b0],c)
     del c
    del a
   del M,ix
   if n%15==0:print('proyeccion',j,int(time.time()-t0))
   n+=1
 np.save(DATA/'atac_proy.npy',out)
 print('fin proyeccion',int(time.time()-t0),np.mean(out[0].sum(axis=1)>0))
if __name__=='__main__':
 if not (DATA/'atac_cuenta.npz').exists():count_groups()
 banks=markers()
 if not (DATA/'atac_proy.npy').exists():project(banks)
