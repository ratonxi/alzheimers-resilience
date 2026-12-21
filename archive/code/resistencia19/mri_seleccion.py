"""Selección anatómica con reserva externa e interna separada. Recalcular hasta los escalados."""
from volumen import *
from itertools import combinations
from functools import lru_cache
from collections import Counter
LAMBDA=np.array([.01,.1,1.,10.,100.,1000.])
IT='Inferior Temporal Cortex Volume'
def nested(d,target='memoria',signal='puntuacion',mask=False,tau=False,check=False):
 cols=[k for k in d if k.endswith(' Cortex Volume') and k!='Hemisphere Cortex Volume']+['Hippocampus Volume']
 if mask:cols.remove('Parahippocampal Cortex Volume')
 names=['sin_regiones']+cols+['cresta_'+str(k) for k in LAMBDA]
 m=len(cols);n=len(d);full=np.arange(n)
 A=d[cols].to_numpy(dtype=float)
 A=np.log(np.where(A>0,A,np.nan))
 assert np.isnan(A).sum()==int(not mask)
 C=np.column_stack([np.ones(n),d[COV].values,np.log(d.corteza)])
 if tau:C=np.c_[C,d.tau]
 C=np.c_[C,d[signal]]
 y=d[target].to_numpy()
 assert np.isfinite(np.c_[C,y]).all()
 @lru_cache(maxsize=None)
 def pred(omit):
  test=np.array(omit)
  tr=full[~np.isin(full,test)]
  assert len(test) in (1,2,3) and len(tr)==n-len(test)
  raw=A[tr]
  means=np.nanmean(raw,axis=0)
  V=np.where(np.isnan(A),means,A)-means
  V=V/V[tr].std(axis=0,ddof=1)
  assert np.isfinite(V).all()
  out=[]
  for w in (C[:,:-1],C):
   X=w[tr];z=V[tr];k=X.shape[1];t=y[tr]
   assert np.linalg.matrix_rank(X)==k
   pinv=np.linalg.pinv(X)
   B=pinv@np.column_stack([t,z])
   Y=t-X@B[:,0];Z=z-X@B[:,1:]
   mu=w[test]@B[:,0]
   testZ=V[test]-w[test]@B[:,1:]
   each=(Y@Z)/(Z*Z).sum(axis=0)
   U,s,W=np.linalg.svd(Z,full_matrices=False)
   betas=W.T@(((U.T@Y)*s)[:,None]/(s[:,None]**2+(len(tr)-1)*LAMBDA[None,:]))
   p=np.column_stack([mu,mu[:,None]+testZ*each,mu[:,None]+testZ@betas])
   if check and (len(test)==1 or omit in [(0,1),(3,4),(1,2,3),(4,6,9)]):
    # Repetir con la ecuación completa para cada familia, incluyendo todos los términos de control.
    for i,c in enumerate(cols):
     xm=np.c_[w,V[:,i]]
     assert np.allclose(p[:,1+i],xm[test]@np.linalg.lstsq(xm[tr],t,rcond=None)[0],atol=1.e-10,rtol=1.e-8)
    xm=np.c_[w,V]
    for j,a in enumerate(LAMBDA):
     beta=np.linalg.solve(xm[tr].T@xm[tr]+np.diag([0.]*k+[a*(len(tr)-1)]*m),xm[tr].T@t)
     assert np.allclose(p[:,1+m+j],xm[test]@beta,atol=1.e-10,rtol=1.e-8)
   out.append(p)
  result=np.stack(out,axis=1)
  assert np.isfinite(result).all() and result.shape==(len(omit),2,len(names))
  return result
 def estimate(exclude=(),main_only=False):
  taken=full[~np.isin(full,exclude)]
  def ask(idx,other=()):
   k=tuple(sorted(exclude+(idx,)+other))
   return pred(k)[k.index(idx)]
  outer=[];inside=[]
  for i in taken:
   outer.append(ask(i))
   inner=np.array([ask(j,(i,))-y[j] for j in taken if i!=j])
   inside.append((inner**2).mean(axis=0))
  outer=np.stack(outer);inside=np.stack(inside)
  ix=np.arange(len(taken));rows=[];sel=[]
  for fam,options in [('todas',np.arange(len(names))),('una',np.arange(m+1)),('cresta',np.r_[0,np.arange(m+1,len(names))]),('ITG_fijo',np.array([names.index(IT)])),('sin_regiones',np.array([0]))]:
   for choice in ['comun','separada']:
    if main_only and (fam!='todas' or choice!='comun'):continue
    if len(options)==1 and choice=='separada':continue
    ib=options[inside[:,0,options].argmin(axis=1)]
    ia=ib if choice=='comun' else options[inside[:,1,options].argmin(axis=1)]
    er0=y[taken]-outer[ix,0,ib]
    er1=y[taken]-outer[ix,1,ia]
    rm0,rm1=map(lambda e:np.sqrt((e**2).mean()),[er0,er1])
    tag=dict(objetivo=target,medida=signal,familia=fam,eleccion=choice,ajuste='sin_parahipocampo' if mask else 'tau' if tau else 'estandar')
    rows.append(dict(**tag,n=len(ix),rmse0=rm0,rmse=rm1,mejora=100*(1-rm1/rm0),fav=int((abs(er1)<abs(er0)).sum()),
     mae0=abs(er0).mean(),mae=abs(er1).mean(),mediana0=np.median(abs(er0)),mediana=np.median(abs(er1)),ITG0=int((ib==names.index(IT)).sum()),ITG=int((ia==names.index(IT)).sum())))
    if not main_only:
     for label,idx in [('anatomia',ib),('con_senal',ia)]:
      for j,count in Counter(idx).items():
       sel.append(dict(**tag,modelo=label,opcion=names[j],n=count))
  return rows,sel
 rows,sel=estimate()
 if check:
  influence=[]
  print('Referencia',rows[0],flush=True)
  for i in range(n):
   influence.append(estimate((i,),True)[0][0])
  tab=pd.DataFrame(influence)
  original=rows[0]
  original.update(min_omite=tab.mejora.min(),max_omite=tab.mejora.max(),positivas=int((tab.mejora>0).sum()))
  assert pred.cache_info().currsize==n+n*(n-1)//2+n*(n-1)*(n-2)//6
  print('Comprobadas todas las exclusiones',pred.cache_info().currsize,flush=True)
 pred.cache_clear()
 return rows,sel
def histologia(f):
 rows=[]
 _,_,st,*_=tissue()
 train=st.index.difference(ids)
 for subset,label,g,s in data_xy():
  if subset!='exacta':continue
  t=f.loc[s.index].dropna(subset=['derecho']).copy()
  t['densidad']=np.log(s.Sst)
  for key,col in [('ITG',IT),('MTG','Middle Temporal Cortex Volume')]:
   t['volumen']=np.log(t[col]);t['restante']=np.log(t.corteza-t[col])
   terms=['edad','mujer','derecho','restante']
   for tag,a in [('todos',t),('sin_entrenamiento',t[~t.index.isin(train)])]:
    assert a.puntuacion.notna().all()
    for x in ['densidad','puntuacion']:
     v=ajustar(a,'volumen',x,terms)
     rows.append(dict(etiqueta=label,region=key,muestra=tag,medida=x,**v))
 q=pd.DataFrame(rows)
 save(q,'mri_histologia')
 print(q.query("etiqueta=='actual' and region=='ITG'")[['muestra','n','medida','r','p']].round(5).to_string(index=False),flush=True)
def main():
 a,f,t=conjunto()
 histologia(f)
 results=[];selection=[]
 for kw in [dict(check=True),dict(mask=True),dict(tau=True),dict(signal='ARN'),dict(signal='ATAC'),dict(target='casi')]:
  u,v=nested(t,**kw);results+=u;selection+=v
 df=pd.DataFrame(results)
 save(df,'mri_eleccion');save(pd.DataFrame(selection),'mri_selecciones')
 print(df[df.familia.eq('todas')&df.eleccion.eq('comun')][['objetivo','medida','ajuste','mejora','fav','min_omite','max_omite','ITG']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':main()
