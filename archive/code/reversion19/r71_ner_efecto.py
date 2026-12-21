"""Evaluación de ensayos e indicadores frente a otra magnitud en datos públicos.
Análisis de exactitud experimental, sin decisión terapéutica ni extrapolación humana.
"""
from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy import stats
from sklearn.metrics import roc_auc_score
from r71_clases import versions,predict,source,prepare
from r71_ner_modelo import source0
from rdkit import RDLogger
def data(path,lab,src):
 a,b,h=source0(src)
 vals=[]
 for s,j in [(a,'serie'),(b,'prueba')]:
  f=s.iloc[1:].reset_index(drop=True).copy();f.columns=['code','SMILES','inchi','id','name','ner','clase']
  f['origen']=j
  vals.append(f)
 v=pd.concat(vals,ignore_index=True)
 v['ner']=v.ner.astype(float);v['clase']=v.clase.astype(int)
 obs=pd.read_parquet(path/'ner_pronostico.parquet')
 v=v.merge(obs,left_on='SMILES',right_on='s',validate='1:1')
 assert len(v)==447
 d=h.iloc[2:].copy().reset_index(drop=True)
 d.columns=[str(x) for x in d.columns]
 assert h.iloc[1,1]=='DruMAP_ID_nosalt'
 d=d.rename(columns={'1':'code','4':'SMILES','10':'human','11':'rat','12':'lab_h','13':'lab_r','14':'wt','18':'ko','16':'wt_uu','20':'ko_uu'})
 assert set(v.loc[v.origen.eq('prueba'),'code'])==set(d.code)
 q=v[v.origen.eq('prueba')].merge(d[['code','SMILES','human','rat','lab_h','lab_r','wt','ko','wt_uu','ko_uu']],on=['code','SMILES'],validate='1:1')
 assert len(q)==50
 for k in ['human','rat','wt','ko','wt_uu','ko_uu']:q[k]=pd.to_numeric(q[k],errors='coerce')
 assert (q.human-q.ner).abs().max()<.0005 and ((q.human-q.ner).abs()>1.e-6).sum()==4
 assert np.array_equal(q.clase.ne(0),q.lab_h.eq('sub'))
 assert q[['wt','ko','wt_uu','ko_uu']].min().min()>0
 q['log_efecto']=np.log(q.ko_uu/q.wt_uu);q['log_total']=np.log(q.ko/q.wt)
 joint=q.dropna(subset=['log_efecto','log_total'])
 assert (joint.log_efecto-joint.log_total).abs().max()<1.e-7
 p=lab/'data/bbb/processed'
 pp=prepare(pd.read_parquet(p/'pgp_broccatelli.parquet'),'canonical_smiles',True)
 pk=prepare(pd.read_parquet(p/'kpuu_brain.parquet'),'canonical_smiles',True)
 x,_=source(src)
 z=x.dropna(subset=['Pgp_substrate','clave'])
 sub=z[z.hoja.eq('S2')].reset_index(drop=True)
 assert len(sub)==607
 for a in [v,q,sub]:
  a['padre_base']=a.padre.str.slice(0,14)
  a['agrupada']=a.padre_base.fillna(a.base)
  assert a.agrupada.notna().all()
 for y in [q,v]:
  for key,f in [('kpuu',pk),('pgp',pp),('s2',sub),('s1',z[z.hoja.eq('S1')])]:
   y['coincide_'+key]=y.clave.isin(f.clave)
   y['vista_'+key]=y.agrupada.isin(set(f.base)|set(f.padre.str[:14]))
  y['dentro']=y.bbb_domain_flag.eq('small_molecule_in_domain')
  y['inh']=y.pred_p_pgp_inhibition.where(y.dentro)
  y['exposicion_prevista']=y.pred_kpuu.where(y.dentro)
  # Ratios altos de transporte se asocian en principio a una exposición menor.
  y['inversa_kp']=-np.log(y.exposicion_prevista)
  y['etiqueta_s2']=y.clave.map(sub.groupby('clave').Pgp_substrate.first())
 # Prevent any connectivity shared across this entire evaluation set and the S2 training data.
 pool=sub[~sub.agrupada.isin(v.agrupada)].copy()
 print('Etiquetas P-gp para el modelo después de retirar la serie completa',len(pool),int(pool.Pgp_substrate.sum()),flush=True)
 for label,train in [('s2',pool),('chembl',pool[pool.fuente.eq('ChEMBL')])]:
  assert not set(train.agrupada)&set(v.agrupada)
  all0=pd.concat([train,v.assign(fuente='Watanabe')],ignore_index=True)
  Z,B,K,G=versions(all0)
  preds=predict(Z,B,K,all0.fuente.to_numpy(str),all0.Pgp_substrate.fillna(0.).to_numpy(int),np.arange(len(train)),np.arange(len(train),len(all0)))
  for name in ['huellas','arboles','similitud']:
   key=label+'_'+name
   v[key]=preds[name]
   q[key]=q.SMILES.map(v.set_index('SMILES')[key])
 return v,q
def ranks(a):
 r=stats.rankdata(a,axis=1)
 r=r-r.mean(1,keepdims=True)
 u=np.linalg.norm(r,axis=1,keepdims=True)
 return np.divide(r,u,out=np.full_like(r,np.nan),where=u>0)
def comp(d,y,x,ref,rep=3999):
 a=d.dropna(subset=[y,x,ref]).copy()
 n=len(a)
 if n<9 or a[y].nunique()<2 or a[x].nunique()<2 or a[ref].nunique()<2:return {}
 boot=np.random.default_rng(55002).integers(0,n,(rep,n),dtype=np.int16)
 boot=np.concatenate([np.arange(n)[None,:],boot])
 ry=ranks(a[y].to_numpy(dtype=float)[boot])
 rs=[(ry*ranks(a[col].to_numpy(dtype=float)[boot])).sum(1)for col in [x,ref]]
 values=dict(n=n)
 for name,u in [('rho',rs[0]),('referencia',rs[1]),('diferencia',rs[0]-rs[1])]:
  values[name]=u[0];values['li_'+name],values['ls_'+name]=np.nanquantile(u[1:],[.025,.975])
  values['validas_'+name]=int(np.isfinite(u[1:]).sum())
 return values
def scoring(v,q,out):
 cmpv=[];evals=[];overlap=[]
 arms=['inh','s2_arboles','s2_huellas','s2_similitud','chembl_arboles','chembl_huellas','chembl_similitud','etiqueta_s2','inversa_kp']
 for name,x in [('todo',v),('prueba',v[v.origen=='prueba']),('serie',v[v.origen=='serie']),('completo_uu',q.dropna(subset='log_efecto'))]:
  overlap.append(dict(grupo=name,n=len(x),estructuras=x.clave.nunique(),conectividades=x.agrupada.nunique(),**x.loc[:,x.columns.str.startswith(('coincide_','vista_','dentro'))].sum().to_dict()))
  if name=='completo_uu':continue
  for origin,small in [('toda',x),('sin_inhibicion',x[~x.vista_pgp]),('sin_inhibicion_ni_s2',x[~x.vista_pgp&~x.vista_s2])]:
   for arm in arms:
    tmp=small.dropna(subset=[arm,'inh'])
    if len(tmp)<10 or tmp[arm].nunique()<2:continue
    for target,keep,pos in [('no_baja',tmp,tmp.clase.ne(0)),('alta_contra_baja',tmp[tmp.clase.ne(1)],tmp[tmp.clase.ne(1)].clase.eq(2))]:
     z=keep
     if pos.nunique()<2:continue
     cmpv.append(dict(grupo=name,restriccion=origin,modelo=arm,clase=target,positivas=int(pos.sum()),auc=roc_auc_score(pos,z[arm]),**comp(z,'ner',arm,'inh')))
 for label,a in [('total',q),('sin_solape_inhibicion',q[~q.vista_pgp]),('sin_solape_s2',q[~q.vista_s2])]:
  for target in ['log_efecto','log_total']:
   for arm in ['human','rat']+arms:
    r=comp(a,target,arm,'inh',9999)
    if r:evals.append(dict(grupo=label,objetivo=target,indicador=arm,referencia_modelo='inh',**r))
   for arm in ['human','inh','s2_arboles','s2_similitud']:
    r=comp(a,target,arm,'rat')
    if r:evals.append(dict(grupo=label,objetivo=target,indicador=arm,referencia_modelo='rat',**r))
 for k,d in [('solapamiento',overlap),('transporte',cmpv),('bomba',evals)]:
  df=pd.DataFrame(d)
  df.to_csv(out/('r71_ner_'+k+'.tsv'),sep='\t',index=False)
  if k=='solapamiento':print(df.to_string(index=False),flush=True)
  if k=='bomba':print(df.query("grupo=='total' and objetivo=='log_efecto' and referencia_modelo=='inh'")[['indicador','n','rho','li_rho','ls_rho','diferencia','li_diferencia','ls_diferencia']].round(3).to_string(index=False))
def main(path,lab,src,out):
 RDLogger.DisableLog('rdApp.*')
 v,q=data(path,lab,src)
 scoring(v,q,out)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
