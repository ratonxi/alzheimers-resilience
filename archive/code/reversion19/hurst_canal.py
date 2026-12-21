from hurst_audit import *
from collections import Counter
import warnings
metrics=['Abundance','Abundances (Normalized)','Abundances (Scaled)','Abundances (Grouped)']
def header(fn):
 h=next(csv.reader(fn.open(encoding='UTF8'),delimiter='\t'))
 return h
def mapping(h,m):
 mp={}
 for j,q in enumerate(h):
  if q.startswith(m+':'):
   a=re.search(r': F(\d+): (\d+[NC]?),',q)
   if not a:a=re.search(r': F(\d+), (\d+[NC]?)',q)
   assert a,q
   mp[f'b{int(a.group(1)):02d}.'+a.group(2)]=j
 return mp
def cross():
 p=next(C.glob('*040224*InputFiles.txt'))
 a=pd.read_csv(p,sep='\t').dropna(subset=['Study File ID'])
 x=pd.to_numeric(a['Study File ID'].astype(str).str.extract(r'F(\d+)\.')[0])
 y=pd.to_numeric(a['File Name'].str.extract('(?:cgaiteri_b)([0-9]+)')[0])
 assert len(x)==624 and x.eq(y).all() and x.value_counts().eq(24).all()
def load_pd():
 cross()
 fn=next(C.glob('pride_040*Proteins.txt'))
 assert digest(fn)==fn.with_name(fn.name+'.miembro.tsv').read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
 cache=C/'hurst_PD.parquet'
 if not cache.exists():
  h=header(fn)
  d=key_file()
  keys=['Accession','Master','Protein FDR Confidence: Combined','# Peptides','# PSMs','# Unique Peptides']
  names=keys.copy()
  for met in metrics:
   mp=mapping(h,met);assert set(mp)==set(d.index)
   names+=[h[mp[t]] for t in d.index]
  t=pd.read_csv(fn,sep='\t',usecols=names,low_memory=False)
  print('PD',t.shape,t.Master.value_counts().head(3).to_dict(),flush=True)
  t=t[names].copy()
  for k in keys[3:]:t[k]=pd.to_numeric(t[k],errors='coerce')
  q=t[names[len(keys):]].apply(pd.to_numeric,errors='coerce')
  out=pd.concat([t[keys],q],axis=1)
  out.to_parquet(cache,index=False)
 return pd.read_parquet(cache)
def extract_matrix(t,met):
 n=metrics.index(met)
 k=key_file().index
 a=t.iloc[:,6+n*286:6+(n+1)*286].T
 a.index=k;a.columns=t.Accession.to_numpy()
 return a
def comparison():
 d,m,p,Y,V,G,core=design()
 t=load_pd()
 a=t[t.Accession.isin(m.uniprot)].copy()
 print('known',a.shape,a.Master.value_counts().head(4).to_dict(),a.Accession.nunique())
 a=a[~a.Accession.duplicated(keep=False)]
 sm=[];tech=[]
 for met in metrics:
  y=extract_matrix(a,met)
  x=Y.loc[:,y.columns]
  valid=x.notna().all(axis=0)&y.gt(0.).all(axis=0)
  cm=x.columns[valid]
  if len(cm)<100:continue
  u=np.log2(y[cm].values)
  r=x[cm].values
  res=u-r
  # Center each protein before matching; uncentered correlations would reflect abundance.
  z=u-u.mean(axis=0);w=r-r.mean(axis=0)
  err=abs(res)
  h1=np.linalg.norm(z,axis=1);h2=np.linalg.norm(w,axis=1)
  c=(z@w.T)/(h1[:,None]*h2[None,:])
  best=c.argmax(axis=1)
  matched=best==np.arange(len(c))
  uc=res-res.mean(axis=1)[:,None]
  s=dict(metodo=met,m=len(cm),n=len(d),error=abs(res).mean(),error_centrado=abs(uc).mean(),mediana=abs(res).mean(axis=1).mean(),
   exactas=int(np.sum(err<1.e-6)),nivel99=np.quantile(err,.99),cor_med=np.median(c.diagonal()),cor_min=c.diagonal().min(),
   mejor=int(matched.sum()),cambia_lote=int(np.sum(d.lote.values[best]!=d.lote.values)),
   cambia_canal=int(np.sum(d.tag.values[best]!=d.tag.values)))
  sm.append(s)
  suma=np.exp2(u).sum(axis=1)
  for role,g in d.assign(intensidad=suma).groupby('dx'):
   tech.append(dict(metodo=met,grupo=role,n=len(g),mediana=g.intensidad.median(),mediana_log=np.log2(g.intensidad).median(),cvar=g.intensidad.std()/g.intensidad.mean()))
  if s['mejor']<len(d):
   p0=pd.crosstab(d.tag.to_numpy(),d.tag.values[best])
   print(met,'match_tags',len(p0),p0.max(axis=1).sum(),p0.idxmax(axis=1).values[:13])
 df=pd.DataFrame(sm);save(df,'hurst_columnas');save(tech,'hurst_tecnica')
 print(report(df,None,4))
 if not df.mejor.max()==len(d):
  print('Revisar etiquetas antes de usar')
if __name__=='__main__':comparison()
