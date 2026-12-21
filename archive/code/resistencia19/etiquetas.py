from vgf_fina import donor_stat,rare,bh,primary,METH
from etiquetas_extraer import *
from identidad import build,raw
from programas import CLASSES
def read_blind(source):
 # Se utiliza el denominador completo para definir los estratos aun cuando se observan pocas copias.
 if source in primary:
  if source=='MTG':
   f=build(True);f['SST']=raw().SST;f['accepted']=f.accept;f['med']=f.method
  else:f=pd.read_parquet(DATA/f'multi_{source}.parquet')
  x=pd.read_parquet(DATA/f'par_{source}.parquet')
  assert np.array_equal(x.SST,f.SST)
  for key in ['lib','VGF','CORT','NPY']:f[key]=x[key]
  m=f.med.eq(METH[primary[source]])
  yield 'SEA-AD',source,'ARN',f[f.accepted&m]
  if source=='MTG':
   yield 'SEA-AD',source,'ARN_multi',f[f.accepted&~m]
   a=f[f.aaccept].copy();a['pred']=a.apred
   yield 'SEA-AD',source,'ATAC_multi',a
 elif source=='46':
  f=pd.read_parquet(r46/'pred46.parquet')
  f['n']=f.counts_n;f['g']=f.genes;f['lib']=f['sample']
  for key in ['counts','spliced','unspliced']:
   p=pd.read_parquet(DATA/f'par_46_{key}.parquet');assert np.array_equal(p.SST,f[key+'_SST'])
   for gene in ['VGF','SST','CORT','NPY']:
    f[key+'_'+gene]=p[gene]
    if key=='counts':f[gene]=p[gene]
  for area,t in f[f.ok&f.qc].groupby('reg',observed=True):yield 'GSE263468',area,'ARN',t
 else:
  f=pd.read_parquet(DIR/('GSE'+source)/'predicciones.parquet')
  f['id']=f.persona;f['lib']=f.codigo
  x=pd.read_parquet(DATA/f'par_{source}.parquet');assert np.array_equal(x.SST,f.SST)
  for key in ['VGF','NPY','CORT']:f[key]=x.get(key,np.nan)
  for area,t in f[f.qc&f.acepta].groupby('region'):yield 'GSE'+source,area,'ARN',t
def indexing(dat,pre):
 dn_names,dn,count=np.unique(dat.id.to_numpy(str),return_inverse=True,return_counts=True)
 D=pd.DataFrame({'dn':dn,'lib':dat.lib.astype(str),'dep':np.digitize(dat.n,[2000,3000,4000,6000,10000,16000,25000,40000])})
 def form(d):return pd.factorize(pd.MultiIndex.from_frame(d))[0]
 def terc(vec):
  b=vec.groupby([D.dn,D.lib,D.dep]).rank(method='average',pct=True)
  return np.digitize(b,[1./3,2./3])
 ret={'biblioteca':form(D),'complejidad':form(D.assign(div=terc(dat.g/dat.n)))}
 if pre:ret['procesado']=form(D.assign(div=terc(dat.spliced_n/(dat.spliced_n+dat.unspliced_n+1))))
 return dn,count,ret
def prob(n,x,m):
 return rare(n,x,m) if m else (x>0).astype(float)
def analyse(cohort,area,method,table):
 out=[]
 rng=np.random.default_rng(69225)
 pre=cohort=='GSE263468'
 for c in ['Sst','Pvalb','Vip','L2/3 IT']:
  t=table.loc[table.pred==CLASSES.index(c)].reset_index(drop=True)
  if t.empty:continue
  for m in ([4000,1500,0] if c=='Sst' else [4000]):
   u=t.loc[t.n>=(m or 1500)].reset_index(drop=True)
   if len(u)<1:continue
   dn,count,layers=indexing(u,pre)
   pairs=[('VGF','SST')]
   if c=='Sst' and m==4000:
    pairs+=[('VGF','CORT'),('VGF','NPY')]
   if pre and c=='Sst' and m!=0:
    pairs+=[(v+'_VGF',s+'_SST') for v in ['spliced','unspliced'] for s in ['spliced','unspliced']]
   for va,vb in pairs:
    if u[va].isna().any() or u[vb].isna().any():continue
    n=u.n.to_numpy(float);a=u[va].to_numpy(float);b=u[vb].to_numpy(float)
    if m:
     assert np.all(n>=a+b)
     p=prob(n,a,m);z=prob(n,b,m);j=np.maximum(0,p+z-prob(n,a+b,m))
    else:p=prob(n,a,m);z=prob(n,b,m);j=p*z
    assert np.max(j-np.minimum(p,z))<1e-6
    freq=np.bincount(dn,weights=p);size=len(count)
    main=c=='Sst' and (va,vb)==('VGF','SST')
    for lab,ix in layers.items():
     if not main and lab!='biblioteca':continue
     value,d,valid=donor_stat(p,z,j,ix,dn,size)
     for mode,nreq,preq,ireq in [('fijo',20,3,1.5),('laxo',10,2,1)]:
      if not main and mode!='fijo':continue
      good=(count>=nreq)&(freq>=preq)&((count-freq)>=preq)&(d>=ireq)
      v=value[good];k=len(v)
      info=[cohort,area,method,c,m or 'nativa',va,vb,lab,mode,size,len(u),int(count[good].sum()),int(valid[good].sum()),k]
      res=[np.nan]*7
      if k>=6:
       ci=np.quantile(rng.choice(v,size=(9999,k),replace=True).mean(axis=1),[.025,.975])
       if k<=16:
        signs=1-2*((np.arange(2**k)[:,None]>>np.arange(k))%2)
        p0=(abs(signs@v)>=abs(v.sum())-1.e-10).mean()
       else:p0=(1+(abs(rng.choice([-1.,1.],size=(19999,k))@v)>=abs(v.sum())-1.e-10).sum())/2.e4
       res=[v.mean(),ci[0],ci[1],int((v>0).sum()),p0,(v.sum()-v.max())/(k-1),(v.sum()-v.min())/(k-1)]
      out.append(info+res)
 return out
def main():
 rows=[]
 for code in sys.argv[1:] or ['MTG','DFC','STG','HIP','46','188545','157827','147528','129308']:
  for source,area,method,df in read_blind(code):
   print(source,area,method,len(df),flush=True)
   rows+=analyse(source,area,method,df)
  gc.collect()
 s=pd.DataFrame(rows,columns='fuente region metodo tipo profundidad geneA geneB control umbral personas perfiles incluidos usados n dif li ls positivos p min_sin max_sin'.split())
 s['q']=bh(s.p)
 sel=(s.tipo=='Sst')&(s.geneA=='VGF')&(s.geneB=='SST')&(s.umbral=='fijo')&(s.control=='biblioteca')&(s.profundidad==4000)
 s.loc[sel,'q_principal']=bh(s.loc[sel,'p'])
 save(s,'par_interino' if sys.argv[1:] else 'par_independiente');print(s[sel].drop(columns=['tipo','control','geneA','geneB','profundidad','umbral']).round(4).to_string(index=False),flush=True)
if __name__=='__main__':main()
