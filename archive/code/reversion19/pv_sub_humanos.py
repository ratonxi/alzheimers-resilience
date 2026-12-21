from pv_sub_placas import *
from r6_gran_def_prot import grams,SITES,cleanfit,gen
from gvd_cognicion import permute
from scipy.special import expit
PRIM_H=['accion','salud_6','accion_ortogonal','lista45','GABA_ref']
LOC_H=['perfil_local','media_50']
TRUTH=PRIM_H+LOC_H
def studies():
 for k in SITES:
  for var in ['basico','pre','pre_post','lesiones','baja','interaccion','continuo']if k=='P2'else ['cel_sin','local','amplio','externo_pre']:
   if var in ['baja','interaccion','continuo']:
    d,z,cc,versions=gen('P2')
    if var=='baja':d=d[d.alta==0];conf=cc['basico'];key='libre'
    elif var=='interaccion':conf=cc['basico']+['libre','alta'];key='int'
    else:conf=cc['basico']+['alta'];key='cog'
    u,Z,fr=cleanfit(d,conf,key=key,lot=True);x=z.loc[u.index].astype(float).dropna(axis=1)
    y=u[key].to_numpy(dtype=float)
   elif var=='lesiones':
    from hurst_local import mix,covars
    d,z,cc,versions=gen('P2');conf=cc['lesiones']
    valid=mix(d[d.alta==1].dropna(subset=conf),'libre');X0=covars(valid,['lote']+conf)
    M=np.c_[X0,valid.libre];h=(M*np.linalg.pinv(M).T).sum(axis=1)
    assert (h>.99999).sum()==1
    alt=cleanfit(valid.iloc[np.flatnonzero(h<.99999)],conf,key='libre',lot=True)
    if alt is None:
     print('No hay soporte HC3 para lesiones en el diseño seleccionado', flush=True);continue
    u,Z,fr=alt;x=z.loc[u.index].astype(float).dropna(axis=1)
    y=u.libre.to_numpy(dtype=float)
   else:u,Z,x,y,H,conf=grams(k,var)
   assert np.linalg.matrix_rank(Z)==Z.shape[1]
   yield k,var,u,Z,x,y,conf
def regress_many(x,y,Z):
 # Una fila por donante. HC3 y predicción por omisión de un sujeto sin recalibrar controles.
 n=len(y);M=np.column_stack([Z,y]);df=n-M.shape[1]
 assert df>1 and np.linalg.matrix_rank(M)==M.shape[1]
 H=np.eye(n)-Z@np.linalg.pinv(Z);v=H@y;u=v/(v@v)
 d=x.to_numpy(float);w=H@d;b=u@d
 resid=w-v[:,None]*b
 h0=1-np.diag(H);h=h0+u*v
 if h.max()>=.9999:return None
 dx=resid/(1.-h[:,None])
 se=np.linalg.norm(u[:,None]*dx,axis=0)
 p=2*stats.t.sf(abs(b/se),df)
 press=np.linalg.norm(dx,axis=0)/np.sqrt(n)
 press0=np.linalg.norm(w/(1.-h0[:,None]),axis=0)/np.sqrt(n)
 frac=100*(1-press/press0)
 r=(v@w)/np.maximum(np.linalg.norm(v)*np.linalg.norm(w,axis=0),1e-14)
 alt=b[None,:]-dx*u[:,None]
 out=pd.DataFrame(dict(perfil=x.columns,n=n,gl=df,b=b,se=se,p=p,r=r,li=b-se*stats.t.ppf(.975,df),ls=b+se*stats.t.ppf(.975,df),mejora=frac,omite_min=alt.min(axis=0),omite_max=alt.max(axis=0),mismo=((np.sign(b)[None,:]*alt)>0).sum(axis=0)))
 assert np.isfinite(out.p).all()
 return out
def press_reverse(W,yy,X,zz):
 # El resultado añadido al segundo conjunto de controles es el perfil de la intervención.
 u=W[['salud_6','accion','perfil_local','media_50']].values
 def score(z):
  a=np.c_[X,z]if z is not None else X
  H=np.eye(len(yy))-a@np.linalg.pinv(a)
  assert np.diag(H).min()>1e-5
  return np.sqrt(np.mean(((H@yy)/np.diag(H))**2))
 out=[]
 for label,ji in [('ninguno',[]),('salud',[0]),('accion',[1]),('local',[2,3]),('salud_local',[0,2,3])]:
  err=score(u[:,ji])
  for j in range(4):
   if j in ji:continue
   rm=score(u[:,ji+[j]])
   y=pd.DataFrame({'extra':u[:,j]})
   t=regress_many(y,yy,np.c_[X,u[:,ji]])
   if t is None:continue
   q=t.iloc[0];out.append(dict(fondo=label,extra=['salud_6','accion','perfil_local','media_50'][j],n=len(yy),base=err,ajustado=rm,mejora=100*(1-rm/err),r=q.r,p=q.p))
 return out
def make_local(x,g,hom,X,sens):
 nm=score_names(X.columns,x,hom)
 z=X[nm.values].copy();z.columns=nm.index
 s=x.loc[z.columns];target=s.pmax<.05
 if sens=='recorte':
  drop=s.b.abs().nlargest(math.ceil(len(s)*.01)).index
  z=z.drop(columns=drop);s=s.loc[z.columns];target=s.pmax<.05
 # Medidas separadas, con signo positivo de proximidad a la placa en el ratón.
 wts={'perfil_local':normalized(s.b),'media_50':target/target.sum()-(~target)/(~target).sum()}
 where=s.b.where(~target,0.)
 v=where[~target]
 wts['sin_50']=pd.Series(normalized(v),index=v.index).reindex(s.index,fill_value=0.).to_numpy()
 t=pd.DataFrame(wts,index=s.index);assert abs(t.sum(axis=0)).max()<1.e-9
 return z,t,nm
def perms(u,Z,y,W,k):
 # Las permutaciones de residuos mantienen las etiquetas de lote. El ajuste es aproximado.
 labs=None if k=='SMTG'else u.reset_index(drop=True).groupby('lote').indices
 out=[]
 for i,p in enumerate(TRUTH):
  if p not in W:continue
  t=permute(W[p],y,Z,labs,850032+SITES.index(k)*100,39999)
  out.append(dict(perfil=p,**t))
 return pd.DataFrame(out)
def human():
 x,g,panel=panels_all()
 hom=homology()
 ad,r,refs=bases(C)
 fits=[];ps=[];pieces=[];summ=[];details=[];lists=[];adj=[];lst=[]
 for k,var,u,Z,X,y,conf in studies():
  primary=(var=='cel_sin' or var=='basico')
  H=np.eye(len(Z))-Z@np.linalg.pinv(Z);v=H@y
  names=hom
  pred=X.T@(v/(v@v))
  preds=pd.Series(pred.to_numpy(),index=X.columns)
  print(k,var,X.shape,len(Z.T),flush=True)
  for mapping in ['MGI','simbolo']if primary else ['MGI']:
   mp=names if mapping=='MGI'else None
   mid=score_names(X.columns,g,mp)
   c0=g.loc[mid.index];major=primary and mapping=='MGI'
   for mode in ['directa','sin_extremos','sin_APP_APOE']+list(refs) if major else ['directa']:
    call=dict(serie=k,ajuste=var,mapa=mapping,metodo=mode,principal=major and mode=='directa')
    q,w=weights_block(c0,mode,refs)
    if w is None:continue
    sym=mid.loc[w.index]
    assert len(sym)>50 and sym.is_unique
    z=X[sym.to_list()].copy();z.columns=q.index
    W=z@w
    frames=[(z,w,sym)]
    if mode=='directa':
     hz,ht,hnm=make_local(x,g,mp,X,'base')
     W=W.join(hz@ht)
     frames.append((hz,ht,hnm))
    t=regress_many(W,y,Z)
    assert t is not None
    t['marcadores']=0;t['genes']=0;t['r_perfil']=0.;t['rho_perfil']=0.
    for src,wt,translation in frames:
     b=preds.loc[translation.values].to_numpy()
     ww=wt.to_numpy();r0=pd.Index(t.perfil).get_indexer(wt.columns)
     assert np.allclose(t.b.values[r0],b@ww)
     t.loc[r0,'genes']=len(b)
     n=(abs(ww)>1.e-10).sum(axis=0)
     if 'media_50'in wt:n[wt.columns.get_loc('media_50')]=int((wt.media_50>0).sum())
     t.loc[r0,'marcadores']=n
     t.loc[r0,'r_perfil']=scale(ww.T)@scale(b)
     t.loc[r0,'rho_perfil']=scale(rankdata(ww.T,axis=1))@scale(rankdata(b))
     if call['principal']:
      for name in set(wt)&set(TRUTH):
       vals=(b-b.mean())*wt[name].values
       assert np.isclose(vals.sum(),b@wt[name])
       pieces.append(pd.DataFrame(dict(serie=k,perfil=name,gen=translation.values,raton=translation.index,peso=wt[name].values,efecto=b,aporte=vals)))
    for which in ['par','perm','omite']:
     m=t[t.perfil.str.startswith(which)]
     if m.empty:continue
     value=t[t.perfil=='accion'].r.iat[0]
     summ.append(dict(**call,tipo=which,n=len(m),minimo=m.r.min(),maximo=m.r.max(),positivo=(m.r>0).sum(),p=np.mean(abs(m.r)>=abs(value)-1e-10)if which=='perm'else np.nan))
    if call['principal']:
     ps.append(perms(u,Z,y,W,k).assign(serie=k))
     if all(n in W for n in ('accion','perfil_local','media_50','salud_6')):
      adj.extend([dict(serie=k,**val)for val in press_reverse(W,y,Z,None)])
     m=names.loc[names.index.intersection(panel)]
     m=m[m.isin(X.columns)]
     extra=regress_many(X[m.values],y,Z)
     extra['gen']=m.index;extra['grupo50']=extra.gen.isin(x[x.pmax<.05].index)
     details.append(extra.assign(serie=k))
    t=t[~t.perfil.str.startswith(('par','perm','omite'))]
    fits.append(t.assign(**call))
 data=pd.concat(fits,ignore_index=True);p=pd.concat(ps,ignore_index=True)
 data=data.merge(p,on=['serie','perfil'],how='left')
 data.loc[~data.principal,['p_perm','B','seed']]=np.nan
 for group,nn in [(PRIM_H,25),(LOC_H,10)]:
  m=data.principal & data.perfil.isin(group)
  assert m.sum()<=nn
  for s in ['p','p_perm']:
   data.loc[m,s+'_holm'+str(nn)]=holm(np.r_[data.loc[m,s],np.ones(nn-m.sum())])[:m.sum()]
 data['holm_todo']=holm(data.p)
 q=pd.DataFrame(adj);q['holm']=holm(q.p)
 gl=pd.concat(details,ignore_index=True);gl['holm']=holm(gl.p)
 gs=gl[gl.grupo50];gl.loc[gs.index,'holm250']=holm(np.r_[gs.p,np.ones(250-len(gs))])[:len(gs)]
 print(data[data.principal&data.perfil.isin(TRUTH)][['serie','perfil','n','genes','marcadores','r','p','p_perm','p_holm25','p_holm10']].round(5).to_string(index=False),flush=True)
 for key,frame in dict(asociacion=data,sens=pd.DataFrame(summ),componentes=pd.concat(pieces,ignore_index=True),genes=gl,extra=q).items():
  frame=frame.sort_values([i for i in ['serie','ajuste','mapa','metodo','perfil','gen','tipo','extra','fondo'] if i in frame])
  save(frame,'pv_sub_hum_'+key)
if __name__=='__main__':human()
