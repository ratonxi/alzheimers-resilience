"""Prueba del regresor local de Kp,uu en ChEMBL. No confundir LCR con cerebro.
Fuera de las estructuras de entrenamiento no implica independencia de los artículos.
"""
from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy import stats
from sklearn.metrics import roc_auc_score
from r71_archivo import pr,put
from r71_transporte import prepare
from r71_exposicion import nearest
from rdkit import RDLogger
BRAIN='K(p,uu,brain)'
def assemble(path,lab):
 RDLogger.DisableLog('rdApp.*')
 k=pr(path,'kp_completo')
 e=k[k.standard_type.eq(BRAIN)].copy()
 m=pr(path,'kp_pronostico')
 assert e.molregno.nunique()==915 and len(e)==1194
 x=prepare(pd.read_parquet(lab/'data/bbb/processed/kpuu_brain.parquet'),'canonical_smiles',True)
 x['pred_constante']=np.log10(x.kpuu).median()
 a=e.merge(m.drop(columns=['standard_inchi_key','chembl_id']),on='molregno',validate='m:1')
 a=prepare(a,'canonical_smiles',True)
 assert a.error_clave.eq(~a.clave.eq(a.standard_inchi_key)).all()
 known=set(x.base)|set(x.padre.str.slice(0,14))
 a['visto']=a.normalizada.str.slice(0,14).isin(known)|a.standard_inchi_key.str.slice(0,14).isin(known)|a.padre.str.slice(0,14).isin(known)
 a['entrenamiento']=a.clave.isin(x.clave)
 a['doc_visto']=a.groupby('doc_id').visto.transform('max')
 assert not a.loc[~a.visto,'entrenamiento'].any()
 def match(s):
  return a.description.str.contains(s,case=False,na=False)
 a['numerica']=a.standard_relation.eq('=')&a.standard_value.gt(0)&a.standard_units.isna()&a.data_validity_comment.isna()&a.potential_duplicate.eq(0)
 a['dominio']=~a.error_clave&a.bbb_domain_flag.eq('small_molecule_in_domain')&a.pred_kpuu.gt(0)
 a['libre']=match(r'\bunbound\b|\bfree\b')
 a['cerebro']=match('brain')&~match(r'cerebrospin|\bCSF\b|brain slice')
 a['matriz']=np.select([match('plasma')&~match('blood'),match('blood')&~match('plasma')],['plasma','sangre'],default='otra')
 a['direccion']=~match(r'plasma[- /]*(?:to|and|/)[- /]*(?:unbound |free )*brain|blood[- /]*to[- /]*brain')
 a['condicion']=np.select([match(r'deficien|knock[- ]?out|P-gp|BCRP|MDR1|abcg|abcb|co[- ]?admin|co[- ]?treated|inhibitor|with [a-z]+ treatment'),match(r'\bmodel\b|induced|tumou?r|lesion|impaired|transgenic|disease|ligat|[+]'),match(r'predicted|simulated|extrapolated|in vitro|ex vivo')],['bomba','especial','estimada'],default='habitual')
 a['tipo']=np.select([match(r'\bAUC\b'),match(r'cass?ett?e'),match(r'infus|per hour|/hr|\bpump\b'),match(r'\b(?:mins?|h|hours?|hrs?)\b|post-dose')],['AUC','conjunto','infusion','puntual'],default='otra')
 a['es_rata']=a.assay_organism.eq('Rattus norvegicus')
 a['es_raton']=a.assay_organism.eq('Mus musculus')
 a['metodo']=a.numerica&a.dominio&a.cerebro&a.libre&a.direccion&a.condicion.eq('habitual')
 a['incluida']=a.metodo&a.matriz.eq('plasma')&a.es_rata&~a.visto
 a['unica']=a.groupby('clave').molregno.transform('size').eq(1)
 a['umbral']=a.standard_value.ge(.25)
 a['pred_constante']=x.pred_constante.iloc[0]
 a['cercana']=nearest(x.canonical_smiles,a.canonical_smiles)
 a['log']=np.log10(a.standard_value.where(a.standard_value>0))
 a['pre']=np.log10(a.pred_kpuu.where(a.pred_kpuu>0))
 a['en_serie']=a.groupby('doc_id').clave.transform('nunique')>1
 assert a.activity_id.is_unique
 return a
def aggregate(s,by='clave'):
 d=s.groupby(by).agg(y=('log','median'),pred=('pre','median'),estudios=('doc_id','nunique'),registros=('molregno','size'),doc=('doc_id','min'),ensayo=('assay_id','min'),referencia=('pred_constante','mean'),conectividad=('base','first'),temporal=('year','median')).reset_index()
 return d
def effect(z,name):
 n=len(z)
 if n<5:return {}
 y=z.y.to_numpy();p=z.pred.to_numpy()
 u=y>=np.log10(.25);v=p>=np.log10(.25)
 diff=p-y
 q=np.quantile(abs(diff),[.5,.9])
 s=dict(conjunto=name,n=n,n_documentos=z.doc.nunique(),documentos_varios=z.estudios.gt(1).sum(),registros=z.registros.sum(),prevalencia=u.mean(),
  aciertos=(u==v).sum(),fp=int(((~u)&v).sum()),fn=int((u&(~v)).sum()),total_positivos=u.sum(),total_negativos=(~u).sum(),
  factor=10.**q[0],factor90=10.**q[1],sesgo=np.median(diff),factor_sesgo=10.**np.median(diff),
  log_mae=abs(diff).mean(),dentro_de_2=(abs(diff)<=np.log10(2.)).mean(),dentro_de_3=(abs(diff)<=np.log10(3.)).mean(),
  factor_referencia=10**np.median(abs(y-z.referencia.to_numpy())),pred_media=p.mean(),obs_media=y.mean())
 if y.std()>1.e-9 and p.std()>1.e-9:
  s.update(rho=stats.spearmanr(y,p).statistic,r2=1-((p-y)**2).sum()/((y-y.mean())**2).sum())
 if 0<u.sum()<n:s.update(auc=roc_auc_score(u,p),sensibilidad=v[u].mean(),especificidad=(~v[~u]).mean())
 return s
def grouped(s,label,by,B=4999):
 z=aggregate(s,[by,'clave'])
 z['doc']=z[by]
 z=z.sort_values([by,'clave']).reset_index(drop=True)
 metrics=[]
 for key,y in z.groupby(by):
  a=y.y.to_numpy();b=y.pred.to_numpy();c=y.referencia.to_numpy()
  h=np.triu_indices(len(y),1)
  t=np.sign(a[h[0]]-a[h[1]])*np.sign(b[h[0]]-b[h[1]])
  ok=(a[h[0]]!=a[h[1]])
  win=np.where(t==0,.5,(t+1)/2)[ok]
  u=a>=np.log10(.25);v=b>=np.log10(.25)
  cr=ok&(u[h[0]]!=u[h[1]])
  auc=np.where(t==0,.5,(t+1)/2)[cr]
  base=dict(n=len(a),win=win.sum(),pares=len(win),mediana=np.median(abs(a-b)),mediana0=np.median(abs(a-c)),binario=auc.sum(),pares_025=len(auc),bien=(u==v).sum())
  metrics.append(base)
 x=pd.DataFrame(metrics)
 x['acuerdo']=x.win/x.pares.replace(0,np.nan);x['auc']=x.binario/x.pares_025.replace(0,np.nan)
 out=dict(conjunto=label,n=len(z),unidad=by,grupos=len(x),con_pares=x.pares.gt(0).sum(),con_025=x.pares_025.gt(0).sum(),pares=x.pares.sum(),pares025=x.pares_025.sum())
 rng=np.random.default_rng(746819)
 idx=rng.integers(0,len(x),(B,len(x)),dtype=np.int16)
 def store(k,p,vals):
  out[k]=p
  if np.isfinite(vals).sum()>=.9*B:out['li_'+k],out['ls_'+k]=np.nanquantile(vals,[.025,.975])
  out['validos_'+k]=np.isfinite(vals).sum()
 store('factor_grupo',10**x.mediana.median(),10**np.median(x.mediana.to_numpy()[idx],axis=1))
 store('mediana_relativa',10**np.median(x.mediana-x.mediana0),10**np.median((x.mediana-x.mediana0).to_numpy()[idx],axis=1))
 for name,col,den in [('acuerdo','win','pares'),('auc','binario','pares_025')]:
  if x[den].sum()==0:continue
  for how in ['pares','grupos']:
   total=x[col].to_numpy()if how=='pares' else x[name].fillna(0.).to_numpy()
   count=x[den].to_numpy()if how=='pares'else x[name].notna().astype(int).to_numpy()
   n=count[idx].sum(1)
   value=np.divide(total[idx].sum(1),n,out=np.full(B,np.nan),where=n>0)
   store(name+'_'+how,total.sum()/count.sum(),value)
 return out

def cluster(z,nm):
 # Only structures observed in one paper. The resampling unit is the source document.
 s=z[z.estudios.eq(1)]
 if s.doc.nunique()<4:return {}
 a=s.y.to_numpy();p=s.pred.to_numpy();v=s.referencia.to_numpy();y=a>=np.log10(.25)
 g=pd.get_dummies(s.doc,dtype=float).to_numpy()
 t=g.shape[1]
 rng=np.random.default_rng(746820)
 idx=rng.multinomial(t,np.ones(t)/t,4999)
 w=idx@g.T
 w=np.vstack([np.ones(len(s)),w])
 result=dict(conjunto=nm,n=len(s),articulos=t)
 def store(k,vals):
  result[k]=vals[0]
  result['li_'+k],result['ls_'+k]=np.nanquantile(vals[1:],[.025,.975])
  result['n_'+k]=np.isfinite(vals[1:]).sum()
 def med(v):
  perm=v.argsort()
  z=w[:,perm].cumsum(axis=1)
  n=z[:,[-1]]
  a=(z<np.ceil(n/2)).sum(1)
  b=(z<=np.floor(n/2)).sum(1)
  r=v[perm]
  return (r[a]+r[b])/2
 m=med(abs(p-a));m0=med(abs(v-a))
 assert np.isclose(m[0],np.median(abs(a-p)))
 store('factor',10**m)
 store('factor_relativo',10**(m-m0))
 store('exactitud',(w@(y==(p>=np.log10(.25))).astype(float))/w.sum(1))
 if y.sum() and (~y).sum():
  matrix=(np.sign(p[y,None]-p[None,~y])+1)/2.
  num=((w[:,y]@matrix)*w[:,~y]).sum(1)
  den=w[:,y].sum(1)*w[:,~y].sum(1)
  store('auc',np.divide(num,den,out=np.full(len(num),np.nan),where=den>0))
 return result
def analyze(a,out):
 fi=a.es_rata
 counts=[]
 for name,m in [('etiquetadas',a.es_rata),('numericas',a.numerica),('dominio',a.dominio),('libre',a.libre&a.cerebro),('plasma',a.matriz.eq('plasma')&a.direccion),('habitual',a.condicion.eq('habitual')),('ajenas',~a.visto)]:
  fi=fi&m
  v=a.loc[fi]
  counts.append(dict(filtro=name,lecturas=len(v),moleculas=v.molregno.nunique(),docs=v.doc_id.nunique()))
 assert fi.equals(a.incluida)
 d=a.loc[fi]
 common=a.metodo&~a.visto
 groups=[('rata',d),('rata_una',d[d.unica]),('rata_papel',d[~d.doc_visto]),('rata_2024',d[d.year>=2024]),('rata_papel_2024',d[~d.doc_visto&(d.year>=2024)]),
  ('rata_cercana',d[d.cercana>=.60]),('rata_alejada',d[d.cercana<.4]),('rata_no_cercana',d[d.cercana<.60]),
  ('raton',a[common&a.es_raton&a.matriz.eq('plasma')]),('rata_sangre',a[common&a.es_rata&a.matriz.eq('sangre')]),
  ('en_entrenamiento',a[a.metodo&a.es_rata&a.matriz.eq('plasma')&a.visto])]
 for t,h in d.groupby('tipo'):groups.append(('rata_'+t,h))
 for j in [1,2,3]:
  ids=d.groupby('doc_id').clave.nunique().sort_values(ascending=False).head(j).index
  groups.append(('sin_'+str(j)+'_mayores',d[~d.doc_id.isin(ids)]))
 scores=[];gg=[];checks=[]
 for nm,s in groups:
  if s.clave.nunique()<5:continue
  z=aggregate(s)
  scores.append(effect(z,nm))
  if nm in ['rata','rata_papel','rata_papel_2024','rata_2024','raton','sin_1_mayores','sin_3_mayores','rata_no_cercana']:
   checks.append(cluster(z,nm))
   for key in ['doc_id','assay_id']:gg.append(grouped(s,nm,key))
 for key,r in [('filtros',counts),('error',scores),('pares',gg),('intervalos',checks)]:
  v=pd.DataFrame(r)
  v.to_csv(out/('r71_fuera_'+key+'.tsv'),sep='\t',index=False)
  if key=='error':print(v[['conjunto','n','factor','factor_referencia','sesgo','auc','rho','fp','fn']].round(3).to_string(index=False),flush=True)
 cats=['assay_id','ensayo','pubmed_id','assay_organism','matriz','condicion','libre','direccion','tipo','numerica','dominio','visto','doc_visto','incluida']
 summ=a.groupby(cats,dropna=False).size().rename('n').reset_index()
 assert summ.n.sum()==1194
 summ.to_csv(out/'r71_fuera_ensayos.tsv',sep='\t',index=False)
def run(path,lab,out):
 a=assemble(path,lab)
 put(a,path/'kp_procedencia.parquet')
 analyze(a,out)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
