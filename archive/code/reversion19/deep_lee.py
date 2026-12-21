from hurst_local import *
from suplementos import excel
from collections import Counter
@lru_cache(None)
def deep_xlsx():
 k='8825285';p=excel(k)[0]
 path=public(p,pmc(k).rsplit('/',1)[0]+'/'+p,limit=260_000_000,root=C,wait=150)
 return CalamineWorkbook.from_path(str(path))
def deep_book(i):return deep_xlsx().get_sheet_by_index(i).to_python()
def computed(i,force=False):
 def where(m):return C/f'deep_{i}_{m}.parquet'
 assert i in [2,19]
 if force or not all(where(m).exists() for m in ['diseno','tabla','resumen']):
  tab0=deep_book(i)
  l,h=(18,506) if i==2 else (2,534)
  label=tab0[3][l:h]
  assert set(label)=={'AsymAD','AD','Control'}
  df=pd.DataFrame({'dx':label})
  df['libre']=df.dx.eq('AsymAD').astype(float)
  if i==2:
   df[['estudio','placa','canal']]=pd.DataFrame([s.split('.') for s in tab0[4][l:h]])
   df['lote']=df.estudio+'_'+df.placa
   assert df.estudio.value_counts().to_dict()=={'rosmap':328,'banner':160}
   assert not df.duplicated(['lote','canal']).any()
  else:
   df['estudio']='rosmap'
   assert len(set(tab0[4][l:h]))==532
  assert [k.replace('\n','') for k in tab0[4][h:h+3]]==['AD-Control','AsymAD-Control','AD-AsymAD']
  t=pd.DataFrame.from_records(tab0[5:])
  del tab0
  meta=t[[1,h,h+1,h+2,h+3,h+4,h+5,h+6,h+7,h+8]].copy()
  meta.columns=['nombre','ADC','ASC','ADAs','F','P','pAC','pSC','pAS','modulo']
  if i==2:
   meta['gen']=t[2];meta['uniprot']=t[3]
  else:
   meta['correccion']=t[0]
   meta['gen']=t[1].astype(str).str.split('|',regex=False).str[0]
   k=t[0].astype(str).ne('');meta.loc[k,'gen']=t.loc[k,0].astype(str)
  meta['nombre']=meta.nombre.astype(str)
  x=t.iloc[:,l:h].T.reset_index(drop=True).replace({'':np.nan,'NA':np.nan,'NaN':np.nan,'#N/A':np.nan})
  x=x.astype(float)
  x.columns=x.columns.astype(str)
  meta.index=meta.index.astype(str)
  for s in ['ADC','ASC','ADAs','F','P','pAC','pSC','pAS']:meta[s]=pd.to_numeric(meta[s],errors='coerce')
  meta['modulo']=meta.modulo.astype(str)
  meta['gen']=meta.gen.astype(str)
  assert x.shape==(h-l,13541 if i==2 else 15582)
  for m,d in [('diseno',df),('tabla',x),('resumen',meta)]:d.to_parquet(where(m))
 d,x,u=[pd.read_parquet(where(m)) for m in ['diseno','tabla','resumen']]
 assert d.index.equals(x.index) and x.columns.equals(u.index)
 return d,x,u
def verify(d,x,meta):
 v=x.groupby(d.dx).mean()
 chk=pd.DataFrame({'ADC':v.loc['AD']-v.loc['Control'],'ASC':v.loc['AsymAD']-v.loc['Control'],'ADAs':v.loc['AD']-v.loc['AsymAD']})
 return [dict(comparacion=s,n=chk[s].notna().sum(),m=(chk[s]-meta[s]).notna().sum(),
     coincide=(abs(chk[s]-meta[s])<1.e-6).sum(),maxerr=abs(chk[s]-meta[s]).max(),
     r=chk[s].corr(meta[s])) for s in chk]
def main():
 rows=[]
 for i in [2,19]:
  d,x,u=computed(i,force=True)
  print(i,d.groupby(['estudio','dx']).size().to_dict(),x.shape,x.notna().all().sum(),u.gen.is_unique,u.nombre.is_unique,flush=True)
  print(report(u[u.gen.isin(['NRN1','SYN1','SYN2','STXBP1','SYT1'])],'nombre gen ADAs ADC',5),flush=True)
  print(u.gen.head(3).to_list(),u.nombre.iloc[:2].tolist())
  rows+=[dict(tabla=i,**q) for q in verify(d,x,u)]
 print(report(pd.DataFrame(rows)))
 save(rows,'deep_verifica')
if __name__=='__main__':main()
