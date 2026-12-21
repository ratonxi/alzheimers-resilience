"""Asociación con lesión local entre regiones de la misma persona y comprobación transversal.
El archivo de salida solo contiene estimaciones de grupo. No se exportan etiquetas personales."""
from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy import stats
from vf_comun import bh,holm
TARGETS={'tau':'lg_t','amiloide':'lg_a'}
CENTRAL=['pct_ambas','pct_ninguna','pct_exceso','pct_exceso_RAB','pct_RAB3B','log_RAB3B','log_RAB_B_C','log_cinco','log_RPH3A_rel','log_V','logOR_SST_VGF','pct_SST','pct_VGF','pct_solo_SST','pct_solo_VGF','log_RPH3A','log_SST','log_VGF','pb_RAB3B','pb_RPH3A_rel','pb_RAB_B_C','log_SYP','log_GAD2','log_ATP6V1D','log_ATP6V1D_rel','pct_GAD2','log_RSRP1']
LEVEL=['base','calidad','subtipos','mezcla']
def standard(x):
 x=np.asarray(x,float);c=x-x.mean(0)
 return c/np.maximum(np.std(x,axis=0),1e-10)
def covars(q):
 cols=[['rin']+[k for k in q if k.startswith('qc_')],[k for k in q if k.startswith('s_Sst_')],[k for k in q if k.startswith('comp_')]]
 assert [len(u)for u in cols]==[7,19,9]
 for stem,items,dim in zip(['ca','st','co'],cols,[3,3,2]):
  z=standard(q[items]);u,s,v=np.linalg.svd(z,full_matrices=False)
  q[[stem+str(k)for k in range(dim)]]=z@v[:dim].T
 return cols,[['ca0','ca1','ca2'],['st0','st1','st2'],['co0','co1']]
def read(root,code,minimum):
 q=pd.read_parquet(root/(code+'.parquet'))
 t=q[q.n.ge(minimum)&q.tau.notna()&q.ab.notna()].copy().reset_index(drop=True)
 assert not t.isna().any().any()
 return t
def within(q):
 # Descartar participantes sin comparación entre zonas, aunque haya dos tecnologías en una sola.
 return q[q.groupby('grupo').region.transform('nunique')>=2].reset_index(drop=True)
def fit(q,adj,region,wt,exposures,scope='principal',drop=False):
 q=q.reset_index(drop=True)
 ycols=[k for k in q if k.startswith(('pct_','log_','pb_','logOR_'))]
 assert set(CENTRAL)<=set(ycols)
 y=q[ycols].to_numpy(float)
 n=len(q)
 g=pd.get_dummies(q.grupo,dtype=float).to_numpy()
 nr=g.shape[1]
 if region!='intra':assert nr==n
 w=1/q.groupby('grupo').grupo.transform('size').to_numpy(float)if wt else np.ones(n)
 w/=w.mean();root=np.sqrt(w)[:,None]
 a=q[adj].to_numpy(dtype=float)
 blocks=pd.get_dummies(q.bloque,dtype=float).to_numpy()
 X=np.column_stack([blocks,standard(a)if len(adj)else a])
 if region=='intra':X=np.c_[X,g]
 L=q[[TARGETS[p]for p in exposures]].to_numpy(dtype=float)
 X=np.c_[L,X];Xw=root*X;Yw=root*y
 U=np.linalg.pinv(Xw,rcond=1e-9)
 rank=round(np.einsum('ij,ji->',U,Xw))
 assert n>rank+5
 b=U@Yw
 e=Yw-Xw@b
 # El error de cada observación de la misma persona se suma antes de formar la varianza.
 c=nr/(nr-1)*(n-1)/(n-rank)
 H=np.einsum('ij,ji->i',Xw,U)
 rows=[]
 for j,term in enumerate(exposures):
  ok=np.ones(len(X[0]),bool);ok[j]=False
  xx=Xw[:,ok]
  v=Xw[:,j]-xx@(np.linalg.pinv(xx,rcond=1.e-9)@Xw[:,j])
  assert np.linalg.norm(v)>1.e-5 and np.allclose(v/(v@v),U[j],rtol=1.e-5,atol=1.e-7)
  iqr=np.diff(np.quantile(L[:,j],[.25,.75])).item()
  resid=np.diff(np.quantile(v/root[:,0],[.25,.75])).item()
  ii=g.T@(v**2)/(v@v)
  eff=1/(ii@ii)
  if region=='intra':
   ve=(g.T@(U[j,:,None]*e))*np.sqrt(c)
   df=nr-1
  else:
   ve=U[j,:,None]*e/np.maximum(1.-H,1.e-7)[:,None]
   df=n-rank
  se=np.linalg.norm(ve,axis=0)
  tcrit=stats.t.ppf(.975,df)
  good=se>1.e-10
  ratio=np.divide(b[j],se,out=np.zeros_like(se),where=good)
  p=stats.t.sf(np.abs(ratio),df)*2.
  d=pd.DataFrame(dict(escala=scope,ambito=region,ajuste='pendiente',exposicion=term,
   mutuo=len(exposures)>1,indicador=ycols,n=n,personas=nr,nucleos=int(q.n.sum()),rango=rank,gl=df,max_contribucion=ii.max(),
   efectivas=eff,medias=y.mean(0),desv=y.std(0),iqr=iqr,iqr_res=resid,b=b[j],ee=se,
   efecto=iqr*b[j],li=iqr*(b[j]-tcrit*se),ls=iqr*(b[j]+tcrit*se),
   tipico=resid*b[j],li_tipico=resid*(b[j]-tcrit*se),ls_tipico=resid*(b[j]+tcrit*se),
   t=ratio,p=p,q=bh(p),holm=holm(p),constante=~good))
  if drop:
   # Fórmula de eliminación de un conglomerado. Los efectos de persona se anulan al omitirla.
   changes=[]
   for k in range(nr):
    i=np.flatnonzero(g[:,k])
    M=np.eye(len(i))-Xw[i]@U[:,i]
    du=U[j,i]@np.linalg.pinv(M,rcond=1.e-8)@e[i]
    if k==0 or k==nr-1:
     use=g[:,k]==0
     quick=(np.linalg.pinv(Xw[use],rcond=1.e-9)@Yw[use])[j]
     assert np.allclose(b[j]-du,quick,atol=1.e-7)
    changes.append(b[j]-du)
   A=np.array(changes)
   jack=np.sqrt((nr-1)*np.mean(np.square(A-A.mean(0)),0))
   d['sin_uno_min']=A.min(0)*iqr;d['sin_uno_max']=A.max(0)*iqr;d['ee_jack']=jack
   d['p_jack']=2*stats.t.sf(np.abs(b[j])/np.maximum(jack,1.e-12),nr-1)
   d['q_jack']=bh(d.p_jack.to_numpy())
  rows.append(d)
 return pd.concat(rows,ignore_index=True)
def main(root,out):
 vals=[];removed=[];ns=[]
 for code,minimum in [('principal',30),('principal',10),('principal',60),('sin_umbral',30),('alto',30)]:
  primary=code=='principal'and minimum==30
  label=code+'_'+str(minimum)
  q=read(root,code,minimum);cols,pcs=covars(q)
  if primary:
   for key,d in q.groupby('bloque'):
    ns.append(dict(bloque=key,n=len(d),personas=d.grupo.nunique(),n_celulas=d.n.sum(),mediana_n=d.n.median(),tau_0=d.tau.eq(0.).sum(),amiloide_0=d.ab.eq(0.).sum(),iqr_tau=np.diff(np.quantile(d.lg_t,[.25,.75])).item()))
  sub=[('intra',within(q))]
  if primary:
   for b in ['ITG_10xV3.1_HT','MTG_10Xv3.1','STG_10xV3.1_HT','DFC_10Xv3.1','MEC_10Xv3.1']:
    sub.append((b,q[q.bloque.eq(b)].copy()))
  for region,z in sub:
   co=cols if region=='intra'else pcs
   for adj in range(4)if primary else [2,3]:
    for wt in [False,True]if primary and region=='intra' and adj==3 else [False]:
     for terms in [['tau','amiloide']]+([['tau'],['amiloide']]if primary and adj==3 and not wt else []):
      a=fit(z,sum(co[:adj],[]),region,wt,terms,label,drop=primary and len(terms)==2 and not wt)
      a['pesos']='persona' if wt else 'unidad';a['ajuste']=LEVEL[adj]
      vals.append(a)
  if primary:
   for reg in sorted(q.region.unique()):
    z=within(q[q.region!=reg])
    a=fit(z,sum(cols,[]),'intra',False,['tau','amiloide'],label)
    removed.append(a.assign(omitida=reg,ajuste='mezcla'))
  print(label,len(q),len(sub[0][1]),sub[0][1].grupo.nunique(),flush=True)
 a=pd.concat(vals,ignore_index=True);u=pd.concat(removed,ignore_index=True)
 for name,v in [('ajustes',a),('sin_zona',u),('soporte',pd.DataFrame(ns))]:
  v.to_csv(out/('r71_estado_'+name+'.tsv'),sep='\t',index=False)
 z=a.query("escala=='principal_30' and pesos=='unidad' and ambito=='intra' and mutuo and ajuste=='mezcla' and exposicion=='tau'")
 print('Familia',len(z),flush=True)
 print(z[z.indicador.isin(CENTRAL)][['indicador','medias','efecto','li','ls','tipico','p','q','q_jack']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
