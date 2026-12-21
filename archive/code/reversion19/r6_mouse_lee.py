from r6_nuevas_fuentes import *
import numpy as np,pandas as pd,tarfile,io
from scipy import sparse
from scipy.io import mmread
from threadpoolctl import threadpool_limits
from base import save
MP=P/'ratones';MP.mkdir(exist_ok=True)
PANEL={'Exc':'Slc17a7 Slc17a6 Camk2a Nrgn Satb2 Neurod6 Cux2 Grik4 Prox1 Wfs1 Tbr1 Slc30a3',
       'Inh':'Gad1 Gad2 Slc32a1 Sst Pvalb Vip Lhx6 Lamp5 Erbb4 Cck Reln Npy',
       'Ast':'Aqp4 Slc1a2 Slc1a3 Aldh1l1 Gja1 Gfap Clu Sox9 Fgfr3 Plpp3 S100b Aldoc',
       'Mic':'P2ry12 Cx3cr1 Tmem119 Aif1 C1qa C1qb C1qc Ctss Csf1r Hexb Tyrobp Spi1',
       'Oli':'Plp1 Mbp Mog Mobp Mag Mal Sox10 Opalin Olig2 Aspa Cnp Gpr17',
       'OPC':'Pdgfra Cspg4 Vcan Sox6 Ptprz1 Olig1 Gpr17 Cspg5 Lhfpl3 Matn4 Sox10 Tnr',
       'Vas':'Pecam1 Cldn5 Flt1 Kdr Bmp6 Rgs5 Pdgfrb Vtn Col1a1 Slc2a1 Plvap Ly6c1'}
NEU='Syt1 Snap25 Rbfox3 Tubb3 Map2 Dlg4 Syp Stmn2 Syt4 Syn1 Grin1 Scn2a'
SPLICE='Srsf2 Srsf7 Srsf11 Rbm25 Rbm39 Zranb2 Rsrp1 Luc7l2 Luc7l3'.split()
GENES=SPLICE+['Lonp1','Rmdn2','Ndrg4','Rph3a','Nrxn3','Nrxn1','Nrxn2','Vgf','Sst','Nrn1','Nptx2','Nptxr','Gad1','Gad2','Tia1','Fus','Mapt','Tardbp','Srsf1','Srsf3','Srsf4','Srsf5','Srsf6','Srsf9','Srsf10','Srsf12','Srrm2','Cgas','Sting1','Mb21d1','Tmem173','Ifit1','Ifit3','Isg15','Irf7','Cxcl10','C1qa','Gfap','Trem2','Apoe','Clu','Atf3','Hspa9','Clpp','Dnm1','Bdnf','Kcnj6','Ndufs8']
def get_meta(k):
 u=gzip.open(P/f'GSE{k}_series_matrix.txt.gz','rt').read().replace('"','')
 def get(q):return next(l for l in u.splitlines()if l.startswith('!Sample_'+q+'\t')).split('\t')[1:]
 t=pd.DataFrame(dict(gsm=get('geo_accession'),titulo=get('title')))
 for q in u.splitlines():
  if q.startswith('!Sample_characteristics'):
   v=q.split('\t')[1:];col=v[0].split(': ')[0]
   t[col]=[w.split(': ',1)[1]for w in v]
 if k=='297721':
  t['tau']=t.genotype.str.contains('Tau').astype(int);t['cc']=t.genotype.str.contains('CC').astype(int)
  t['batch']=t.treatment.ne('N/A').astype(int);t['trat']=t.treatment.eq('TDI').astype(int)
  assert len(t)==30 and t.groupby(['tau','cc','batch','trat']).size().eq(3).all()
 t['pos']=np.arange(len(t))
 return t
def load_file(ar,files):
 def open_name(pat):
  j=[v for v in files if pat in v.name]
  assert len(j)==1
  return gzip.GzipFile(fileobj=ar.extractfile(j[0]))
 with open_name('features')as f:genes=pd.read_csv(f,sep='\t',header=None,usecols=[0,1],keep_default_na=False,names=['id','gen'])
 with open_name('barcodes')as f:ncell=sum(1 for _ in f)
 with open_name('matrix.mtx')as f,threadpool_limits(limits=2):
  x=mmread(f,spmatrix=True)
  assert x.shape==(len(genes),ncell) and x.data.min()>0 and x.data.max()<2**30
  if x.dtype.kind not in 'ui':assert np.array_equal(x.data,x.data.astype('int32'))
  x=x.T.astype('int32').tocsr()
 x.sum_duplicates();x.eliminate_zeros()
 return x,genes
def annotate(x,labels):
 n=x.sum(axis=1).A1;g=np.diff(x.indptr)
 sym=np.array([r.lower()for r in labels.gen])
 mito=np.char.startswith(sym,'mt-');assert mito.sum()>=10
 mt=x[:,mito].sum(axis=1).A1/np.maximum(1,n)
 def count(s):
  idx=np.isin(sym,[q.lower()for q in s.split()])
  return np.diff(x[:,idx].indptr)
 v=np.stack([count(r)for r in PANEL.values()],axis=1)
 ix=np.argsort(v,axis=1);a,b=np.take_along_axis(v,ix[:,-2:],axis=1).T
 pred=np.array(list(PANEL))[ix[:,-1]]
 winner=(a<b)&(b>=2)
 neu=count(NEU);exc=count('Slc17a7');inhib=count('Gad1 Gad2')
 neuro=(neu>=2)
 cond=winner&((~np.isin(pred,['Exc','Inh']))|neuro)
 lab=np.where(cond,pred,'ind')
 strict=winner&(b>=3)&(b>=a+2)&(((pred=='Exc')&(inhib==0)&(exc>0)&(neu>=3))|((pred=='Inh')&(inhib>0)&(exc==0)&(neu>=3))|(~np.isin(pred,['Exc','Inh'])))
 slc=neuro&(exc>0)&(inhib==0)
 d=pd.DataFrame(dict(n=n,g=g,mt=mt,sel=lab,firme=strict,slc=slc,neu=neu,inh=inhib))
 return d
def groups(d):
 b=d.g.gt(300)&d.g.lt(5000)&d.n.lt(15000)&d.mt.lt(.01)
 filters={'base':b,'amplio':d.g.gt(300)&d.g.lt(7500)&d.n.lt(25000)&d.mt.lt(.03),'alto':b&d.n.ge(1500)}
 for mode,mask in filters.items():
  for lab in ['todos','Exc','Inh','Ast','Mic','Oli','OPC','Vas','Slc','ExcF','InhF','Neu']:
   if lab=='todos':a=mask
   elif lab=='Neu':a=mask&d.sel.isin(['Exc','Inh'])
   elif lab=='Slc':a=mask&d.slc
   elif lab.endswith('F'):a=mask&d.sel.eq(lab[:-1])&d.firme
   else:a=mask&d.sel.eq(lab)
   if a.sum()>=2:yield mode,lab,a
def prepared(k):
 name=P/('GSE'+k+'_RAW.tar');log=pd.read_csv(str(name)+'.origen.tsv',sep='\t')
 assert name.stat().st_size==log.bytes.iat[0] and digest(name)==log.sha256.iat[0]
 m=get_meta(k);ref=None
 with tarfile.open(name,'r')as tar:
  files=[f for f in tar if f.isfile()]
  assert len(files)==3*len(m)
  print(k,len(files),flush=True)
  for v in m.itertuples():
   path=MP/(k+'_'+str(v.pos)+'.npz')
   if path.exists():continue
   sel=[f for f in files if f.name.startswith(v.gsm+'_')]
   x,g=load_file(tar,sel)
   if ref is None:ref=g
   else:assert ref.equals(g)
   if k=='297721':assert set(SPLICE)<=set(g.gen)
   d=annotate(x,g);rows=[];b=[]
   for mode,lab,a in groups(d):
    x0=d[a]
    rows.append(dict(mode=mode,clase=lab,muestra=v.pos,celdas=len(d),n=len(x0),lib=x0.n.sum(),mediana=x0.n.median(),genes=x0.g.median(),mt=x0.mt.mean(),prop=len(x0)/len(d)))
    b.append(a.to_numpy(np.int32))
   H=sparse.csr_matrix(np.stack(b))
   z=(H@x).toarray()
   assert np.array_equal(z.sum(axis=1),[r['lib']for r in rows])
   x.data[:]=1;cnt=(H@x).toarray()
   p=pd.DataFrame(rows)
   p.to_parquet(path.with_suffix('.parquet'))
   tmp=path.with_suffix('.tmp.npz')
   np.savez(tmp,z=z,detect=cnt,g=g.gen.to_numpy(str),ens=g.id.to_numpy(str),sha=log.sha256.iat[0])
   tmp.replace(path)
   print(k,v.pos,x.shape[0],int(p[(p['mode']=='base')&p.clase.eq('Exc')].n.sum()),flush=True)
   del x
def retrieve(k='297721'):
 a=get_meta(k);items=[];x=[];y=[];ref=None
 for v in a.itertuples():
  path=MP/(k+'_'+str(v.pos)+'.npz')
  items.append(pd.read_parquet(path.with_suffix('.parquet')))
  with np.load(path)as f:
   if ref is None:ref=f['g']
   else:assert np.array_equal(f['g'],ref)
   x.append(f['z']);y.append(f['detect'])
 d=pd.concat(items,ignore_index=True).join(a.set_index('pos'),on='muestra',validate='m:1')
 good=~pd.Index(ref).duplicated(keep=False)
 return d,pd.DataFrame(np.vstack(x)[:,good],columns=ref[good]),pd.DataFrame(np.vstack(y)[:,good],columns=ref[good])
if __name__=='__main__':
 for k in ['297721','342037']:
  prepared(k)
  d,x,y=retrieve(k);print(k,d[d['mode'].eq('base')].groupby('clase').n.agg(['min','sum','size']),flush=True)
