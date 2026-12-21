"""Lectura de los archivos públicos procesados y traslado de los 7 modelos anteriores. Archivos por individuo solo en caché local."""
from r6_nuevas_pfc import P,geo272,h5py,sparse
from base import *
from scipy.special import softmax
from functools import lru_cache
import sys
CONT=['297004','222494','287652','243292','272082','Rexach']
CLASSES={0:'Sst',1:'Pvalb',9:'L23-IT'}
LONG=['geno','idp','dx','region','edad','mujer','lote','pTau','beta','PHF','densidad','PMD','br','pmut','riesgo','procedencia']
def gfix(g):
 g=pd.Index(g)
 return pd.DataFrame(dict(simbolo=g,Ensembl=['']*len(g)))
def rds(k):
 d=pd.read_parquet(P/(k+'_orden.parquet'))
 load=lambda h:np.load(P/(k+'_'+h+'.npy'),mmap_mode='r')
 gene=load('genes')
 x=sparse.csr_matrix((load('n'),load('ii'),load('pp')),shape=(len(d),len(gene)),copy=False)
 assert x.has_canonical_format
 return x,gfix(gene),d
def classify(series,mapping):
 y=np.full(len(series),-1)
 for i,pat in mapping.items():
  b=series.str.contains(pat,regex=True,na=False).to_numpy()
  assert (y[b]<0).all()
  y[b]=i
 return y
def mtg():
 x,g,d=rds('297004')
 t=pd.DataFrame(dict(region='MTG',idp=d.individual.astype(str),dx=d.diagnosis.map({'AD':'AD','CNTRL':'control'}).astype(str),edad=d.age.astype(float),mujer=d.sex.eq('F').astype(int),lote=pd.factorize(d.dataset,sort=True)[0],pTau=d.pTau,beta=d.amyloid_beta,PHF=d.PHF1,densidad=d.pct_pTau_pos,PMD=d.PMD,br=d.braak.map({'5-6':5.5,'1-2':1.5,'3-4':3.5,'0':0.,'1':1.,'2':2.,'5':5.,'6':6.}).astype(float),
                     pmut=d.trem2.astype(str),riesgo=d.apoe_group.astype(str)))
 t['tipo']=d.cluster_celltype_global.map({'IN':0,'EN':1}).astype(int)
 t['autor']=classify(d.cluster_celltype,{0:'^IN-SST-',1:'^IN-PVALB$',9:'^EN-L2(?:-3)?$'})
 t['alternativa']=classify(d.anno_lvl_1,{0:'-SST-',1:'-PVALB-',9:'-LINC00507-'})
 t['detalle']=d.cluster_celltype.astype(str)
 t['detalle_alt']=d.anno_lvl_1.astype(str)
 t['mt_original']=d.pc_mito
 t['cruce']=d.sample_id.eq(d.sample_id_corrected)
 assert len(t)==67609 and t.idp.nunique()==53 and t.dx.notna().all()
 return x,g,t
def pfc222():
 x,g,d=rds('222494')
 t=pd.DataFrame(dict(region='frontal',idp=d.Patient.astype(str),dx=d.Diagnosis.map({'E280A':'familiar','Sporadic':'AD','Control':'control'}),mujer=d.Sex.astype(str).str.startswith('F').astype(int),tipo=d['Cluster.id'].map({'GABAergic Neur':0,'Excitatory Neur':1,'Neuronal':2}).fillna(-1).astype(int)))
 t['mt_original']=d['percent.mt']/100
 assert t.idp.nunique()==24 and t.dx.notna().all()
 return x,g,t
def ec287():
 x,g,d=rds('287652')
 t=pd.DataFrame(dict(region='EC',idp=d['sample'].astype(str),dx=np.where(d['sample'].str.startswith('AD'),'inicial','control'),tipo=0))
 assert t.idp.nunique()==10
 return x,g,t
def h5col(f,key,container='obs'):
 p=f[container][key]
 if isinstance(p,h5py.Group):
  a=p['categories'].asstr()[:] if p['categories'].dtype.kind=='O' else p['categories'][:]
  return pd.Series(pd.Categorical.from_codes(p['codes'][:],categories=a))
 if '__categories' in f[container] and key in f[container]['__categories']:
  u=f[container]['__categories'][key]
  return pd.Series(pd.Categorical.from_codes(p[:],categories=u.asstr()[:] if u.dtype.kind=='O' else u[:]))
 return pd.Series(p.asstr()[:] if p.dtype.kind=='O' else p[:])
def h5mat(arr,start=0,end=None):
 assert arr.attrs['encoding-type']=='csr_matrix'
 n,m=arr.attrs['shape'];end=end if end is not None else n
 ptr=arr['indptr'][start:end+1];sl=slice(ptr[0],ptr[-1])
 raw=arr['data'][sl];a=raw.astype('int32')
 assert np.array_equal(a,raw) and np.min(a)>=0
 x=sparse.csr_matrix((a,arr['indices'][sl],ptr-ptr[0]),shape=(end-start,m))
 x.sum_duplicates();x.eliminate_zeros()
 return x
def pfc243():
 with h5py.File(next(P.glob('*243292*.h5ad')),'r')as f:
  x=h5mat(f['X'])
  g=pd.DataFrame(dict(simbolo=h5col(f,'genename','var'),Ensembl=h5col(f,'Ensembl','var')))
  t=pd.DataFrame(dict(region='DLPFC',idp=h5col(f,'sampleID').astype(str),dx=h5col(f,'atscore').map({'A-T-':'control','A+T-':'amiloide','A+T+':'AD'}).astype(str),pmut=h5col(f,'trem2').astype(str),riesgo=h5col(f,'apoe').astype(str),tipo=h5col(f,'final_celltype').astype(str).map({'In':0,'Ex':1}).fillna(-1).astype(int)))
 assert t.idp.nunique()==15 and t.dx.notna().all()
 return x,g,t
def pfc272():
 xx=[];tt=[]
 for i,(_,a,b)in enumerate(geo272()):
  with h5py.File(P/('272082_PFC_'+str(i)+'.h5'))as f:
   m=f['matrix'];ft=m['features']
   ix=ft['feature_type'].asstr()[:]=='Gene Expression'
   x=sparse.csr_matrix((m['data'][:].astype('int32'),m['indices'][:],m['indptr'][:]),shape=tuple(m['shape'][:][::-1]))[:,ix]
   x.sum_duplicates();x.eliminate_zeros()
   q=pd.DataFrame(dict(simbolo=ft['name'].asstr()[:][ix],Ensembl=ft['id'].asstr()[:][ix]))
   if i:pd.testing.assert_frame_equal(g,q)
   else:g=q
   xx.append(x);tt.append(pd.DataFrame(dict(region='PFC',idp=str(i),dx='AD' if a else 'control',lote=b,tipo=2),index=range(x.shape[0])))
 return sparse.vstack(xx,format='csr'),g,pd.concat(tt,ignore_index=True)
def source(k):
 return {'297004':mtg,'222494':pfc222,'287652':ec287,'243292':pfc243,'272082':pfc272,'Rexach':rexach}[k]()
def rexach():
 with h5py.File(next(P.glob('*Rexach*.h5ad')),'r')as f:
  assert h5col(f,'is_primary_data').all()
  g=pd.DataFrame(dict(simbolo=h5col(f,'feature_name','raw/var').astype(str),Ensembl=h5col(f,'_index','raw/var').astype(str)))
  t=pd.DataFrame(dict(region=h5col(f,'tissue').astype(str).map({'primary visual cortex':'V1','Brodmann (1909) area 4':'M1','insular cortex':'INS'}),
    dx=h5col(f,'disease').astype(str).map({'Alzheimer disease':'AD','Pick disease':'Pick','progressive supranuclear palsy':'PSP','normal':'control'}),
    idp=h5col(f,'donor_id').astype(str),mujer=h5col(f,'sex').astype(str).eq('female').astype(int),detalle=h5col(f,'ct_subcluster').astype(str),
    tipo=h5col(f,'cell_type').astype(str).map({'glutamatergic neuron':1,'inhibitory interneuron':0}).fillna(-1).astype(int)))
  assert t.idp.nunique()==40 and t.region.notna().all() and len(t)==432555
  parts=[]
  for i in range(0,len(t),20000):
   n=min(len(t),i+20000)
   a=h5mat(f['raw/X'],i,n)
   parts.append(a[t.tipo.to_numpy()[i:n]>=0])
  x=sparse.vstack(parts,format='csr')
 return x,g,t[t.tipo.ge(0)].reset_index(drop=True)
@lru_cache(None)
def models():
 return [dict(np.load(OLD/f'modelo_rna_{f}.npz')) for f in range(7)]
@lru_cache(None)
def panel():return tab('panel',A/'res')
def mapper(g):
 p=panel()
 x=g.Ensembl.astype(str).str.split('.').str[0].map(pd.Series(p.index,index=p.Ensembl)).fillna(-1).to_numpy(int)
 v=g.simbolo.map(pd.Series(p.index,index=p.simbolo)).fillna(-1).to_numpy(int)
 v[g.simbolo.duplicated(keep=False)|np.isin(v,x)]=-1
 x[(x<0)&(v>=0)]=v[(x<0)&(v>=0)]
 good=np.flatnonzero(x>=0);assert good.size>300
 return sparse.csr_matrix((np.ones(len(good),np.int32),(good,x[good])),shape=(len(g),len(p)))
def predict(x,mp,keep):
 n=x.shape[0]
 y=np.full(n,-1,dtype=np.int16);pmax=np.zeros(n);ok=np.zeros(n,bool)
 for k in range(0,n,2048):
  ii=np.flatnonzero(keep[k:k+2048])+k
  if len(ii)==0:continue
  sub=(x[ii]@mp).toarray()
  probs=[];det=[]
  for a in models():
   v=sub[:,a['sel']].astype('float32')
   det.append((v>0).sum(axis=1))
   v*=np.float32(1000)/np.maximum(v.sum(axis=1,keepdims=True),1)
   z=(np.sqrt(v)-a['mean'])/a['sd']
   u=np.maximum(z@a['W']+a['b'],0)@a['U']+a['d']
   c=a['cal'];probs.append(softmax(u*c[0]+c[1:],axis=1))
  s=np.stack(probs);pr=s.mean(axis=0)
  lab=pr.argmax(1);votes=(s.argmax(axis=2)==lab).sum(axis=0);p=pr.max(axis=1)
  y[ii]=lab;pmax[ii]=p;ok[ii]=(votes>=5)&(np.min(det,axis=0)>=10)&(p>=.90)
 return y,pmax,ok
def tag(k,x,g,t):
 n=len(t)
 assert t.index.equals(pd.RangeIndex(n)) and x.shape==(n,len(g)) and t.idp.notna().all() and t.dx.notna().all()
 assert t.groupby('idp').dx.nunique().max()==1
 t['n']=x.sum(axis=1).A1
 t['ng']=np.diff(x.indptr)
 flag=g.simbolo.str.startswith('MT-',na=False).to_numpy(bool)
 if flag.sum()>5:t['mt']=x[:,flag].sum(axis=1).A1/t.n.clip(lower=1)
 else:
  assert flag.sum()==0 and 'mt_original'in t
  t['mt']=t.mt_original
 t['qc']=t.n.ge(1000)&t.ng.ge(500)&t.mt.lt(.05)
 map0=mapper(g)
 known=np.unique(map0.indices);rate=[np.isin(a['sel'],known).mean() for a in models()]
 print(k,x.shape,'qc',t.qc.sum(),'mt',int(flag.sum()),'cobertura',len(known),round(min(rate),4),round(max(rate),4),flush=True)
 t['cl'],t['prob'],t['firme']=predict(x,map0,(t.qc&t.tipo.ge(0)).to_numpy())
 t['coincide']=(t.cl.isin([0,1])&t.tipo.isin([0,2]))|(t.cl.eq(9)&t.tipo.isin([1,2]))
 t['elegible']=t.qc&t.coincide
 t['geno']=k
 assert t.loc[t.elegible,'cl'].isin(CLASSES).all()
 return t
def masks(k,t):
 if k=='297004':
  for mode in ['autor','alternativa']:
   yield mode,t[mode]
   yield mode+'_qc',t[mode].where(t.qc,-1)
  yield 'autor_comun',t.autor.where(t.elegible,-1)
  yield 'consenso',t.autor.where(t.elegible&t.cl.eq(t.autor),-1)
  yield 'sin_cruce',t.autor.where(t.cruce,-1)
 yield 'modelo',t.cl.where(t.elegible,-1)
 yield 'segura',t.cl.where(t.elegible&t.firme,-1)
 yield 'suelta',t.cl.where(t.qc,-1)
def aggregate(k,x,g,t):
 rows=[];obs=[];block=t.groupby(['idp','region'],sort=True).ngroup().to_numpy()
 z=t.drop_duplicates(['idp','region']);cols=list(t.columns.intersection(LONG))
 pe=t.groupby(['idp','region'])[cols].nunique(dropna=False)
 assert not(pe>1).any().any()
 for lab,cl in masks(k,t):
  a=t.assign(label=cl)
  for j in CLASSES:
   sel=a.index[cl.eq(j)].to_numpy()
   if not len(sel):continue
   codes,idx=np.unique(block[sel],return_inverse=True)
   q=sparse.csr_matrix((np.ones(len(idx),np.int32),(idx,sel)),shape=(len(codes),len(t)))
   y=(q@x).toarray()
   assert np.array_equal(y.sum(axis=1),q@t.n.to_numpy())
   f=a.loc[sel].copy();f['idx']=block[sel]
   h=f.groupby('idx',sort=True)
   v=h[cols].first().assign(nuc=h.size(),lib=h.n.sum(),dep=h.n.median(),genes=h.ng.median(),mt=h.mt.mean(),prob=h.prob.mean(),calidad=h.qc.mean())
   assert np.array_equal(v.index,codes)
   rows.append(v.assign(clase=j,modo=lab));obs.append(y)
 q=pd.concat(rows,ignore_index=True)
 assert not q.duplicated(['modo','idp','region','clase']).any()
 good=~g.simbolo.duplicated(keep=False)&g.simbolo.notna()
 nm=g.loc[good,'simbolo'].to_numpy(str)
 s=np.vstack(obs)[:,good.to_numpy(bool)]
 path=P/(k+'_pb.npz')
 np.savez_compressed(path,genes=nm,x=s)
 q.to_parquet(P/(k+'_pb.parquet'),index=False)
 print(k,'pb',s.shape,flush=True)
def go(k):
 x,g,t=source(k)
 t=tag(k,x,g,t)
 t.to_parquet(P/(k+'_clasificacion.parquet'),index=False)
 print(k,t.groupby(['region','dx']).elegible.sum().to_dict(),flush=True)
 aggregate(k,x,g,t)
if __name__=='__main__':
 for k in sys.argv[1:] or CONT:go(k)
