from hurst_canal import *
from hurst_espejo import keymap,contrast,polish
from hurst_hgnc import archive,load_hgnc
from membrana_placa import annot,mito
from gvd_cognicion import accessions
from functools import lru_cache
import warnings
@lru_cache(None)
def original_nombres():
 fn=next(C.glob('pride_040*Proteins.txt'))
 t=pd.read_csv(fn,sep='\t',usecols=['Accession','Gene Symbol','Description','Master','Entrez Gene ID','Ensembl Gene ID','# PSMs','# Peptides','Protein Group IDs','Protein FDR Confidence: Combined'],low_memory=False)
 assert t.Accession.is_unique and len(t)==50734
 return t.set_index('Accession')
@lru_cache(None)
def lect():
 d,m,p,Y,V,G,core=design()
 assert digest(F/'mmc11.xlsx')=='36e5117ba53aa55891c0d1addbafd2b7dc403763c038b184fe0311bcd0406c03'
 norm=load_pd()
 assert norm.Accession.is_unique
 q=norm.set_index('Accession',drop=False).loc[m.uniprot]
 assert q.Master.eq('IsMasterProtein').all()
 y=extract_matrix(q,metrics[1]);assert y.index.equals(d.index) and y.columns.equals(Y.columns)
 x,m0,_=mk()
 x.columns=m.uniprot
 assert np.nanmin(y.to_numpy())>0 and np.nanmin(x.to_numpy())>0
 same=x.notna()
 assert not (same&y.isna()).any().any()
 assert np.array_equal(x.to_numpy()[same.to_numpy()],y.to_numpy()[same.to_numpy()])
 z=~same&y.notna()
 assert not (z.any(axis=0)&same.any(axis=0)).any()
 r=m.set_index('uniprot').copy()
 r['total19']=same.sum(axis=0);r['totalPD']=y.count();r['faltaban']=z.sum(axis=0)
 r['recupera']=r.faltaban.gt(0);r['vacia']=r.total19.eq(0)
 r['todas']=r.totalPD.eq(286)
 r['rango']=np.select([r.totalPD.eq(0),r.totalPD.lt(143),r.totalPD.lt(286)],['ausente','menos_mitad','parcial'],default='completa')
 r['actual_exacto']=r.index.map(accessions())
 r['actual']=r.index.str.replace(r'-\d+$','',regex=True).map(accessions())
 r['otro_simbolo']=np.where(r.actual_exacto.isna(),'ND',np.where(r.actual_exacto.eq(r.gen),'igual','distinto'))
 r['pep']=q['# Peptides'];r['exclusivos']=q['# Unique Peptides']
 r['conf']=q['Protein FDR Confidence: Combined']
 r['psm']=q['# PSMs']
 w=CalamineWorkbook.from_path(str(F/'mmc11.xlsx'))
 for k,reg in [(12,'BA6'),(13,'BA37')]:
  probs=w.get_sheet_by_index(k).to_python()
  var=[t[0] for t in probs[3:] if t[0]]
  r['var_'+reg]=r.par.isin(var)
  r['anova_'+reg]=r.index.isin(p[reg].index)
  r['b_'+reg]=p[reg].delta
  r['p_'+reg]=p[reg].p
  r['modulo_'+reg]=p[reg].modulo
  assert r['anova_'+reg].sum()==len(p[reg])==7786
 r['ATP5']=r.gen.str.startswith('ATP5',na=False)
 r['mitocarta']=r.actual.isin(mito().index)
 r['mit_uniprot']=r.actual.isin(annot().index[annot().mit])
 r['slug']=r.index.str.contains('-')
 return d,x,y,r,p
def groups(r):
 a=r.groupby(['elegida','vacia','rango','conf']).agg(filas=('gen','size'),t19=('total19','sum'),totalPD=('totalPD','sum'),ganancia=('faltaban','sum'),en_BA6=('anova_BA6','sum'),en_BA37=('anova_BA37','sum'),var_BA6=('var_BA6','sum'),var_BA37=('var_BA37','sum')).reset_index()
 save(a,'huecos_cuantia')
 assert a.filas.sum()==10426 and a.ganancia.sum()==101856 and a.t19.sum()==2159501
 print(report(a,None,3),flush=True)
 a=r.groupby(['elegida','otro_simbolo','recupera']).agg(filas=('gen','size'),t19=('total19','sum'),vacia=('vacia','sum'),ganancia=('faltaban','sum')).reset_index()
 save(a,'huecos_nombres')
 z0=original_nombres().loc[r.index]
 assert z0.Master.eq('IsMasterProtein').all()
 tag=z0['Gene Symbol']
 # Denominador limitado a proteínas donde el depósito tiene alguna medición.
 o=r[r.elegida].copy()
 o['cambia_pd']=np.where(tag[o.index].isna(),'ND',np.where(tag[o.index].eq(o.gen),'igual','distinto'))
 print(pd.crosstab(o.cambia_pd,o.recupera),flush=True)
 print(o.groupby('recupera')[['pep','psm','exclusivos']].median(),flush=True)
 save(o.groupby(['recupera','cambia_pd']).agg(n=('gen','size'),pep=('pep','median'),psm=('psm','median'),exc=('exclusivos','median')).reset_index(),'huecos_etiquetas')
 save(r.reset_index().rename(columns={'uniprot':'ac'}),'huecos_proteinas')
def validate():
 d,x,y,r,p=lect();groups(r)
 keep=r.elegida&r.todas&r.anova_BA6&r.anova_BA37
 genes=r.index[keep]
 data=np.log2(y[genes])
 X=polish(data,d,'sinGIS')
 picked=r.index[keep&r.recupera]
 print(len(genes),len(picked),flush=True)
 rows=[];coef=[]
 for opt in ['tubo','fila']:
  dd=keymap(d,opt)
  for reg in ['BA6','BA37']:
   for tag,lab in [('AsymAD','delta'),('Control','control')]:
    a=dd[dd.zona.eq(reg)&dd.dx.isin(['AD',tag])].copy()
    a['libre']=a.dx.eq(tag).astype(float)
    meas=X.loc[a.libre.eq(1).reindex(X.index,fill_value=False)].mean()-X.loc[a.libre.eq(0).reindex(X.index,fill_value=False)].mean()
    target=p[reg].loc[genes,lab]
    if opt=='tubo':coef.append(pd.DataFrame({'ac':genes,'publicado':target.values,'recuperado':meas.values,'region':reg,'comparacion':tag,'faltaba':r.loc[genes,'recupera'].values}))
    for lab1,s in [('antiguas',~r.recupera),('faltaban',r.recupera),('ATP5',r.ATP5),('completo',np.ones(len(r),bool))]:
     sel=r.index[keep&s]
     h=contrast(p[reg],opt,reg,tag,'sinGIS','sin',X[sel],a,[])
     assert abs(h['r']-meas[sel].corr(target[sel]))<1.e-10
     rows.append(dict(panel=lab1,**h))
 a=pd.DataFrame(rows);save(a,'huecos_valida');save(pd.concat(coef,ignore_index=True),'huecos_efectos')
 print(report(a[a.panel.eq('faltaban')],'orden region contraste m r rho acuerdo top rmse',5),flush=True)
 # El análisis siguiente tiene alcance específico para los casos con medidas parciales.
 with warnings.catch_warnings():
  warnings.filterwarnings('ignore',message='All-NaN slice encountered')
  x=polish(np.log2(y[r.index[r.elegida]]),d,'sinGIS')
 mids=[]
 for opt in ['tubo','fila']:
  dd=keymap(d,opt)
  for reg in ['BA6','BA37']:
   for tag,lab in [('AsymAD','delta'),('Control','control')]:
    a=dd[dd.zona.eq(reg)&dd.dx.isin(['AD',tag])].copy()
    a['libre']=a.dx.eq(tag).astype(float)
    for label,flag in [('parcial',~r.todas),('total',r.todas|~r.todas)]:
     cand=r.index[r.elegida&r.recupera&flag]
     b=[x.loc[a.index[a.libre.eq(t)],cand] for t in [1,0]]
     v=b[0].mean()-b[1].mean()
     obs=p[reg].loc[cand,lab]
     ok=(b[0].count()>1)&(b[1].count()>1)&v.notna()&obs.notna()
     mids.append(dict(orden=opt,region=reg,contraste=tag,panel=label,n=int(ok.sum()),n0=b[1].count()[ok].min(),n1=b[0].count()[ok].min(),r=v[ok].corr(obs[ok]),rho=v[ok].corr(obs[ok],method='spearman'),acuerdo=(v[ok]*obs[ok]>0).mean(),rmse=np.linalg.norm(v[ok]-obs[ok])/np.sqrt(ok.sum())))
 b=pd.DataFrame(mids);save(b,'huecos_valida_parcial')
 print(report(b[(b.panel=='parcial')&(b.orden=='tubo')],'region contraste n n0 n1 r rho acuerdo rmse',4),flush=True)
if __name__=='__main__':validate()
