from paas_datos import *
import re
def sheetitg(j):
 w=CalamineWorkbook.from_path(str(F/'13195_2026_2187_MOESM5_ESM.xlsx'))
 a=w.get_sheet_by_index(j).to_python()
 return pd.DataFrame(a[2:],columns=a[1])
@lru_cache(1)
def inputs():
 m=sheetitg(1);t=sheetitg(2)
 assert t.shape==(3175,272) and len(m)==154
 m=m[m['Analysis Performed'].str.contains('Proteomics')].copy()
 assert len(m)==151 and m['Case ID'].is_unique
 m.index=m['Case ID'].astype(str)
 d=pd.DataFrame({'dx':m.Group,'mujer':m.Sex.eq('F').astype(float),'map':m.Study.str.strip().eq('MAP').astype(float)})
 fields={'edad':1,'pmi':3,'placas':4,'caa':5,'educ':15,'A':18,'B':19,'C':20,'braak':21,'cerad':22,'lewy':24,'tdp':25,'arteriolas':26,'ateroma':27,'macro':28,'micro':29}
 for k,j in fields.items():d[k]=pd.to_numeric(m.iloc[:,j],errors='coerce')
 d['dem']=d.dx.eq('AD').astype(float);d['mci']=d.dx.eq('MCI').astype(float)
 d['alta']=d.dx.ne('Control')
 x=t.iloc[:,32:].apply(pd.to_numeric,errors='coerce').T
 items=x.index.to_series().str.split('__',expand=True)
 assert items.shape[1]==3 and set(items[2])==set(d.index) and (items[0].to_numpy()==d.loc[items[2],'dx'].to_numpy()).all()
 a=x[items[1].eq('p')].set_axis(items.loc[items[1].eq('p'),2].values,axis=0)
 b=x[items[1].eq('np')].set_axis(items.loc[items[1].eq('np'),2].values,axis=0)
 assert a.index.is_unique and b.index.is_unique and set(a.index)==set(d.index[d.alta]) and set(b.index)==set(d.index)
 a=a.reindex(d.index).reset_index(drop=True);b=b.loc[d.index].reset_index(drop=True);d=d.reset_index(drop=True)
 ann=pd.DataFrame({'gen':protein_name(t.Genes),'uniprot':t.ProteinGroupRepresentative,'celula':t['Cell type']})
 assert ann.uniprot.is_unique
 stats0={}
 for j,k in enumerate(['MCI','AD','MCIc','ADc']):
  stats0[k]=t.iloc[:,[4+7*j,6+7*j,7+7*j,8+7*j]].apply(pd.to_numeric,errors='coerce')
  stats0[k].columns=['p','q','dif','t']
 return d,a,b,ann,stats0
def verify(d,a,b,ann,pub):
 rows=[]
 for q,s in pub.items():
  g=q.replace('c','')
  use=d.dx.eq(g)
  if q.endswith('c'):
   v=b[use];u=b[d.dx.eq('Control')]
   diff=v.mean()-u.mean()
   se=np.sqrt(((v.count()-1)*v.var()+(u.count()-1)*u.var())/(v.count()+u.count()-2)*(1/v.count()+1/u.count()))
   df=v.count()+u.count()-2
   n=v.count().clip(upper=u.count())
  else:
   cut=a[use]-b[use]
   diff=cut.mean();se=cut.sem();df=cut.count()-1;n=cut.count()
  calc=pd.DataFrame({'p':2*stdtr(df.to_numpy(dtype=float),-abs(diff/se).to_numpy()),'dif':diff,'t':diff/se})
  for name in calc:
   ok=s[name].notna()&np.isfinite(calc[name])
   mismatch=abs(calc[name]-s[name])
   rows.append(dict(contraste=q,campo=name,universo=len(s),en_fuente=s[name].count(),calculado=np.isfinite(calc[name]).sum(),solape=ok.sum(),
          dentro_1e5=(mismatch[ok]<1.e-5).sum(),dentro_1e4=(mismatch[ok]<1.e-4).sum(),mediana=mismatch[ok].median(),
          maximo=mismatch[ok].max(),r=calc.loc[ok,name].corr(s.loc[ok,name]),signo=(calc.loc[ok,name]*s.loc[ok,name]>=0).mean()))
 return pd.DataFrame(rows)
def meta_stats(d):
 return [dict(grupo=g,n=len(v),campo=k,m=v[k].count(),promedio=v[k].mean(),minimo=v[k].min(),maximo=v[k].max()) for g,v in d.groupby('dx') for k in d if k not in ['dx','dem','alta','mci']]
def main():
 d,a,b,ann,pub=inputs()
 z=verify(d,a,b,ann,pub)
 save(z,'itg_verifica');save(meta_stats(d),'itg_meta')
 print(report(z,'contraste campo en_fuente calculado solape dentro_1e5 mediana maximo r signo',7))
 print(report(pd.DataFrame(meta_stats(d)).query("campo in ['edad','placas','pmi','braak']"),None,2))
 print(ann.celula.value_counts().head(9).to_dict())
 print(ann[ann.gen.isin(['TMEM30A','ATP8A1','PLD3','NRN1','SEPT5','SYN1'])].assign(n=a[d.alta].count(),m=b.count()).to_string(index=False))
if __name__=='__main__':main()
