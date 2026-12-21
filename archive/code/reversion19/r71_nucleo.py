"""Funciones de la versión 7.1. No requieren originales, red, GPU, torch ni pesos.
Capa de evidencia, identificación de fracciones de Elmkvist y clasificación de disparos.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
VERSION='7.1'
OLD='pred_p_pgp_efflux'
NEW='pred_p_pgp_inhibition'
LABS=['ABCB1_sustrato','ABCG2_sustrato','ABCB1_inhibe','ABCG2_inhibe']
FRAC={'S2':'insoluble','S3':'insoluble','S5':'sinaptosomas_F4','S6':'sinaptosomas_F3'}
UNIPROT={'VGF':'O15240','RPH3A':'Q9Y2J0','SCG2':'P13521','SCG3':'Q8WXD2','SNAP25':'P60880','SYN1':'P17600',
         'SYT1':'P21579','STXBP1':'P61764','SYP':'P08247','RAB3B':'P20337'}
RAPID=['SYP','SYN1','SYT1','SNAP25','STXBP1']
def require(ok,txt):
 if not ok:raise ValueError(txt)
def bbb(d):
 """Solo para la salida de score_local de esta R7 o para las columnas de su modelo sin renombrar.
 No renombrar así otras fuentes. Se crea una vista nueva que no arrastra decisiones antiguas."""
 require(isinstance(d,pd.DataFrame)and d.columns.is_unique,'Columnas de entrada')
 require((OLD in d)^(NEW in d),'Indicar exactamente un campo de inhibición del modelo Broccatelli')
 z=pd.DataFrame(index=d.index)
 for a in ('pred_p_bbb','pred_kpuu','cns_mpo'):
  z[a]=pd.to_numeric(d[a],errors='raise')
 z[NEW]=pd.to_numeric(d[NEW if NEW in d else OLD],errors='raise')
 for k in ['pred_p_bbb',NEW]:
  require((z[k].between(0.,1.)|z[k].isna()).all(),'Valor de probabilidad fuera de rango')
 require((z.cns_mpo.between(0.,6.)|z.cns_mpo.isna()).all(),'CNS-MPO inválido')
 require(((z.pred_kpuu.gt(0)&np.isfinite(z.pred_kpuu))|z.pred_kpuu.isna()).all(),'Kp,uu debe ser positivo')
 z['bbb_domain_flag']=d['bbb_domain_flag'].fillna('UNKNOWN')if 'bbb_domain_flag'in d else 'UNKNOWN'
 domain=z.bbb_domain_flag.eq('small_molecule_in_domain')
 ok=domain&z[['pred_p_bbb','pred_kpuu','cns_mpo']].notna().all(axis=1)
 lv=np.log10(z.pred_kpuu)
 z['bbb_indice_recalculado']=((.40*z.pred_p_bbb+.35*((lv+1.50)/1.50).clip(0,1)+.15*(z.cns_mpo/6.).clip(0,1))/.90).where(ok)
 for c in LABS:
  evidence=d[c]if c in d else pd.Series('UNKNOWN',index=d.index)
  evidence=evidence.fillna('UNKNOWN').astype(str)
  require(evidence.isin(['UNKNOWN','POSITIVO','NEGATIVO','CONFLICTO']).all(),'Una puntuación no es una clasificación experimental')
  src='fuente_'+c
  ref=d[src].fillna('UNKNOWN').astype(str).str.strip()if src in d else pd.Series('UNKNOWN',index=d.index)
  require((evidence.eq('UNKNOWN')|(~ref.isin(['UNKNOWN',''])&~ref.str.contains('predic',case=False))).all(),'Falta fuente de la clasificación de '+c)
  z[c]=evidence;z[src]=ref
 z['estado_modelo']=np.where(ok,'EXPLORATORIO','SIN_PUNTUACION')
 z['inhibicion_predicha_uso']='REVISAR_INTERACCIONES'
 z['exposicion_humana_verificada_aqui']='UNKNOWN'
 z['version']=VERSION
 return z
def fresh(scoring_function,df,col,model_dir):
 """Inyección explícita del motor de confianza del usuario. Devuelve únicamente métricas reetiquetadas."""
 out=scoring_function(df.copy(),col,model_dir)
 require(out.index.equals(df.index)and out[col].equals(df[col]),'El motor cambió el orden de entrada')
 return bbb(out)
def elmkvist(table,accessions,values,cases):
 """Columnas por posición. 'values' contiene log2 de intensidades y la primera dimensión es proteína."""
 require(table in FRAC,'Identificador de hoja desconocido')
 m=np.asarray(cases)
 X=np.array(values,dtype=float)
 ids=pd.Index(accessions)
 require(m.dtype==np.bool_ and m.ndim==1 and X.shape==(len(ids),len(m))and ids.is_unique,'Ejes y accesiones')
 require(min(m.sum(),(~m).sum())>=2,'Se necesitan al menos dos observaciones por grupo')
 g={k:X[ids.get_loc(v)]for k,v in UNIPROT.items()if v in ids}
 require({'VGF','RPH3A'}<=set(g),'Faltan las dos accesiones de control')
 if table in ('S5','S6'):
  require(set(RAPID+['SCG2','SCG3'])<=set(g),'Faltan referencias en sinaptosomas')
 require(all(np.isfinite(v).all()for v in g.values()),'Mediciones incompletas')
 if set(RAPID)<=set(g):g['SSV5']=np.mean([g[k]for k in RAPID],axis=0)
 if {'SCG2','SCG3'}<=set(g):g['SCG23']=(g['SCG2']+g['SCG3'])/2
 g['ninguna']=np.zeros(len(m))
 tests=[]
 for key,ref in [('VGF','ninguna'),('RPH3A','ninguna'),('VGF','SCG23'),('RPH3A','SSV5'),('SCG23','SSV5'),('VGF','SSV5'),('RAB3B','SSV5')]:
  if key not in g or ref not in g:continue
  x=g[key]-g[ref]
  a,b=x[m],x[~m]
  fx=stats.ttest_ind(a,b,equal_var=False)
  lo,hi=fx.confidence_interval()
  beta=a.mean()-b.mean()
  v,l,h=100*np.expm1(np.log(2)*np.array([beta,lo,hi]))
  tests.append(dict(tabla=table,fraccion=FRAC[table],analito=key,referencia=ref,n_ad=len(a),n_ctrl=len(b),log2=beta,porcentaje=v,li=l,ls=h,p=float(fx.pvalue)))
 return pd.DataFrame(tests)
def validate_counts(x):
 t=np.asarray(x)
 require(t.ndim==2 and t.shape[0]>0 and t.shape[1]>=2 and np.issubdtype(t.dtype,np.integer),'Usar contadores de disparos enteros')
 require(t.min()>=0 and int(t.max())*t.shape[1]<=3037000499,'Riesgo de desbordamiento o recuento negativo')
 return t.astype(np.int64)
def exact(a,b,target=0):
 """Clasificación frente al máximo en un señuelo distinto. El silencio es 0/1 y los empates valen medio.
 La tasa de identificación estricta solo puntúa el máximo único positivo."""
 u=validate_counts(a);v=validate_counts(b)
 require(u.shape[1]==v.shape[1]and isinstance(target,int)and 0<=target<u.shape[1],'Exigir las mismas poblaciones y un índice válido')
 x=u[:,target];y=v.max(1);m=u.sum(1);n=v.sum(1)
 lhs=x[:,None]*np.maximum(n,1)[None,:]
 rhs=np.maximum(m,1)[:,None]*y[None,:]
 w=((lhs>rhs)+.5*(lhs==rhs))
 win=x>np.delete(u,target,axis=1).max(1)
 active=w[np.ix_(m>0,n>0)]
 return dict(n=len(x),m=len(y),auc=float(w.mean()),auc_activos=float(active.mean())if active.size else None,
         aciertos=int(win.sum()),empates_entre_pistas=int((lhs==rhs).sum()),
         empates_maximo_con_actividad=int(((x==np.delete(u,target,axis=1).max(1))&(m>0)).sum()),
         sin_pista=int((m==0).sum()),sin_senuelo=int((n==0).sum()))
def second(a,b,new=1,old=0):
 """Pista válida y señuelo tras una primera pista. Una arquitectura es una unidad emparejada."""
 u=validate_counts(a);v=validate_counts(b)
 require(u.shape==v.shape and new!=old and min(new,old)>=0 and max(new,old)<u.shape[1],'Dos tareas de la misma arquitectura')
 def win(arr,pos):return arr[:,pos]>np.delete(arr,pos,axis=1).max(1)
 c=win(u,new);r=win(v,old)
 return dict(n=len(c),actualiza=int(c.sum()),retiene=int(r.sum()),ambas=int((c&r).sum()),
        sin_respuesta_valida=int((u.sum(1)==0).sum()),sin_respuesta_ambigua=int((v.sum(1)==0).sum()),
        puntuacion=float(.5*(c.mean()+r.mean())))
