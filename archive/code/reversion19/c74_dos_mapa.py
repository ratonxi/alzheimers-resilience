"""Independent session acceptance and dropout in CPFE and MOF. Geometry is blind to activity."""
from c74_imputar import *
from c74_umbral import hit
from c74_otras_matrices import windows
RULES={'principal':(3,.85,0.),'estricto':(2,.90,.10)}
def register(x,y,m,side):
 a,b=lookup(x),lookup(y)
 k=np.array(sorted(a.keys()));u=np.array([a[j]for j in k]);truth=np.array([b.get(j,-1)for j in k])
 t=truth>=0
 na=int(t.sum())
 if na<2:return None
 rng=np.random.default_rng(746336+m['animal']*10+side)
 cv=np.empty(len(k),int)
 for z in [t,~t]:cv[z]=rng.permutation(z.sum())%5
 p=np.zeros((3,len(k),2));n=np.zeros(len(k),int)
 for i in np.unique(cv):
  keep=cv==i
  pr,an,d=predict(x,y,k[keep],k[keep])
  p[:,keep]=pr;n[keep]=an
 assert np.min(n)>=1 and np.isfinite(p).all()
 v=y['coord']
 assert np.isfinite(v).all()
 sim=x['patch'][u].astype(float)@y['patch'].astype(float).T
 dist=cdist(p[-1],v,'sqeuclidean')
 main=candidate(dist,sim);neg=candidate(dist,sim,truth)
 j=main['j'];ii=np.arange(len(k))
 r=dict(**m,sentido=side,idx=u,ref=truth,clave=k,anclas=na,usadas=n,apta=na>=8,pliegue=cv,
        conocida=t,coincide=j==truth,seleccionada=y['good'][j],incompatible=np.isin(y['tag'][j],k)&(truth!=j),
        alterna_aceptada=y['good'][neg['j']],**main,**{'sin_'+h:w for h,w in neg.items()})
 for e,label in enumerate(['traslacion','afin','local']):
  r[label]=np.where(t,np.linalg.norm(p[e]-v[truth],axis=1),np.nan)
 assert np.all((truth<0)|(neg['j']!=truth))
 w=pd.DataFrame(r)
 for name,par in RULES.items():
  w[name]=hit(w,par)&w.reciproco.to_numpy()
  w[name+'_neg']=hit(w,par,'sin_')
  w[name+'_giro']=0;w[name+'_giro_rech']=0
  assert not w.loc[w[name],'j'].duplicated().any()
 w['giro_n']=0
 for theta in np.arange(8)*np.pi/4:
  pos=p[-1]+24*np.array([np.cos(theta),np.sin(theta)])
  inside=((pos>=0)&(pos<np.array([y['w'],y['h']]))).all(1)
  sc=pd.DataFrame(candidate(cdist(pos,v,'sqeuclidean'),sim))
  w['giro_n']+=inside.astype(int)
  for name,par in RULES.items():
   sel=hit(sc,par)&inside
   w[name+'_giro']+=sel.astype(int)
   w[name+'_giro_rech']+=(sel&~y['good'][sc.j]).astype(int)
 return w
def annotate(w,z,g,task):
 j=w.j.to_numpy()
 a,b=windows(task)[0]
 assert np.array_equal(g['accepted'][j],w.seleccionada)
 w['n_fuente']=counts(z,a,b)[w.idx]
 w['n_destino']=np.where(g['has'][j],counts(g,a,b)[j],np.nan)
 w['prob']=g['ml_keep_probability'][j]
 w['borde']=w.prob.between(.64,.72,inclusive='left')
 for k in ('delete','merge','decision'):
  if k in g:
   w[k]=g[k][j].astype(float) if k in ('merge','delete')else g[k][j]
 return w
def summary(t,task):
 r=[]
 for (j,side),z in t.groupby(['animal','sentido']):
  for source in ['todas','activas']:
   a=z if source=='todas'else z[z.n_fuente>0]
   for label in RULES:
    x=a[a.conocida];y=a[~a.conocida];u=y[y[label]&~y.seleccionada]
    v=y[y[label]&y.seleccionada]
    meta=dict(tarea=task,animal=j,grupo=z.grupo.iloc[0],cond=z.cond.iloc[0],sentido=side,regla=label,fuente=source,apta=z.apta.iloc[0])
    r.append(dict(**meta,total=len(a),n=len(x),ausentes=len(y),aciertos=sum(x[label]&x.coincide),
        errores=sum(x[label]&~x.coincide),falsas=sum(x[label+'_neg']),falsas_rech=sum(x[label+'_neg']&~x.alterna_aceptada),
        encontradas=len(u),aceptadas=len(v),conflictos=v.incompatible.sum(),frontera=u.borde.sum(),baja=sum(u.prob<.64),sin_prob=sum(u.prob.isna()),marca_borrar=sum(u['delete']>0),de_fusion=sum(u.decision=='from_merge'),marca_fusion=sum(u['merge']>0),
        sin_columna=u.n_destino.isna().sum(),cero=sum(u.n_destino==0),evento=sum(u.n_destino>0),
        cinco=sum(u.n_destino>=5),giro=y.giro_n.sum(),coincide_giro=y[label+'_giro'].sum(),
        rechazada_giro=y[label+'_giro_rech'].sum(),error_med=x.local.median(),error90=x.local.quantile(.9)))
 b=pd.DataFrame(r);private(b,'dos_cuentas_'+task)
 v=[]
 for source in ('todas','activas'):
  for label in RULES:
   for direction in ('ambos',0,1):
    for nmin in [0,8,50]:
     y=b[(b.regla==label)&(b.fuente==source)]
     n=t.groupby('animal').anclas.first()
     y=y[y.animal.map(n)>=nmin]
     if direction!='ambos':y=y[y.sentido==direction]
     for (gg,arm),a in [(('todos','todos'),y)]+list(y.groupby(['grupo','cond'])):
      if len(a)==0:continue
      c=a.drop(columns=['animal','sentido','apta','error_med','error90']).sum(numeric_only=True).to_dict()
      z=a.groupby('animal')
      avg=lambda field,den:(z[field].sum()/z[den].sum().replace(0,np.nan)).mean()
      v.append(dict(tarea=task,grupo=gg,cond=arm,sentido=direction,fuente=source,regla=label,min_anclas=nmin,ratones=a.animal.nunique(),
        **c,media_aciertos=avg('aciertos','n'),media_falsas=avg('falsas','n'),media_rech=avg('encontradas','ausentes'),media_rech_giro=avg('rechazada_giro','giro'),
        mediana_error=a.error_med.median(),mediana_p90=a.error90.median()))
 x=pd.DataFrame(v);out(x,'dos_mapa_'+task)
 print(x.query("grupo=='todos'and sentido=='ambos'and regla=='principal'and min_anclas==8").round(5).to_string(index=False),flush=True)
def run(task):
 frames=[];p=[]
 for m,g,ids in groups(task):
  assert len(g)==2
  x,y=map(crop,ids)
  n=len(set(lookup(x))&set(lookup(y)))
  p.append(dict(**m,n=n))
  for side in [0,1]:
   w=register(*([x,y]if not side else [y,x]),m,side)
   if w is None:continue
   frames.append(annotate(w,g[side],g[1-side],task))
  print(task,m['animal']+1,flush=True)
 a=pd.DataFrame(p);q=a.groupby(['tarea','grupo','cond'],as_index=False).agg(ratones=('n','size'),menos_dos=('n',lambda x:sum(x<2)),menos_ocho=('n',lambda x:sum(x<8)),minimo=('n','min'),maximo=('n','max'),anclas=('n','sum'))
 out(q,'dos_soporte_'+task);print(q.to_string(index=False),flush=True)
 t=pd.concat(frames,ignore_index=True)
 private(t,'dos_mapa_'+task)
 summary(t,task)
if __name__=='__main__':
 for task in sys.argv[1:]or ['CPFE','MOF']:run(task)
