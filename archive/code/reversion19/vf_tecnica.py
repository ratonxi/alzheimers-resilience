"""Diseño de cuatro grupos, lote y canal explícitos. Las salidas son estadísticas de grupo."""
from vf_pares import *
from vf_maximos import largest
from vf_comprobar import alltests
from scipy import linalg
def tc(m):
 return np.c_[pd.get_dummies(m.lote,dtype=float),pd.get_dummies(m.canal,dtype=float,drop_first=True)]
def group(m):
 return np.column_stack([np.ones(len(m)),m.sana,m.alta,m.inter])
def controls(m):return np.c_[(m.edad-90)/5,m.mujer]
def ranks(m,vs):
 B=tc(m)
 D=group(m)
 T=(B-D@(np.linalg.pinv(D)@B))
 N=linalg.orth(T)
 assert N.shape==(102,21)and abs(D.T@N).max()<1.e-10
 rows=[]
 for k,v in vs.items():
  A=v.to_numpy()
  vals=np.linalg.svd(A,compute_uv=False)
  rank=(vals>vals[0]*max(A.shape)*np.finfo(float).eps).sum()
  proj=abs(N.T@A)
  known=linalg.null_space(A.T)
  assert rank==81
  s=np.linalg.svd(N.T@known,compute_uv=False)
  assert s.min()>1-1.e-10 and proj.max()<1.e-8
  # Proyección desde cero y sin el grupo clínico.
  random=abs(linalg.orth(B-B.mean(axis=0)).T@A).max()
  rows.append(dict(matriz=k,n=len(A),m=A.shape[1],repetidas=v.duplicated().sum(),rango=rank,nulo=known.shape[1],lote_canal=N.shape[1],singular_81=vals[80],singular_82=vals[81],cos_min=s.min(),residuo_max=proj.max(),prueba_sin_proteger=random))
 return pd.DataFrame(rows)
def full(m,method='ambos'):
 G=group(m)
 terms=dict(alta=[0,1,0,1],baja=[0,1,0,0],media=[0,1,0,.5],interaccion=[0,0,0,1])
 T=tc(m)
 with_age='sin_edad'not in method
 if 'sin_tecnica'in method:T=T[:,:1]
 if 'solo_lote'in method:T=T[:,:m.lote.nunique()]
 X=np.c_[G,controls(m)if with_age else np.empty((len(m),0)),T[:,1:]]
 terms={k:np.r_[t,np.zeros(len(X[0])-4)]for k,t in terms.items()}
 assert np.linalg.matrix_rank(X)==X.shape[1]
 return X,terms
def model(m,Z,method='ambos'):
 Y=Z.to_numpy()
 X,T=full(m,method)
 U=np.linalg.pinv(X)
 B=U@Y
 E=Y-X@B
 df=len(Y)-X.shape[1]
 hat=(X*U.T).sum(axis=1)
 assert hat.max()<1.-1.e-8
 for term,w in T.items():
  wt=w@U
  bi=wt@Y
  # HC3. Los vectores por persona también proporcionan la eliminación exacta de una fila.
  hc=E*(wt/(1-hat))[:,None]
  clas=E*np.sqrt((wt@wt)/df)
  yield term,bi,dict(clasico=clas,HC3=hc),df
def scans(m,y,version):
 labels=y.columns.to_numpy()
 i,j=indices(labels)
 focus='CCK VGF SST CHGB CHGA TAC1 SCG2 SCG3 NPY APP'.split()
 keep=np.isin(labels[i],focus)&np.isin(labels[j],focus)
 pairs=[];ps=[]
 for term,b,v,df in model(m,y):
  bt=b[i]-b[j];sub=[]
  for key,E in v.items():
   se=np.sqrt(norms(E.T@E,i,j,-1))
   p=2*stats.t.sf(abs(bt/se),df)
   ps.append(p)
   pos=keep.copy()
   pos[np.argsort(p)[:12]]=True
   pairs.append(pd.DataFrame(dict(escala=version,term=term,error=key,a=labels[i[pos]],b=labels[j[pos]],gl=df,efecto=bt[pos],ee=se[pos],p=p[pos],puesto=stats.rankdata(p,method='min')[pos],pares=len(p),holm=holm(p)[pos],bh=bh(p)[pos],indice=np.flatnonzero(pos)+(len(ps)-1)*len(p))))
 out=pd.concat(pairs,ignore_index=True)
 p=np.concatenate(ps)
 out['holm8']=holm(p)[out.indice]
 return out.drop(columns='indice')
def panel(y):
 r=y[[k for k in ['VGF','CCK','SST','APP','TAC1','SCG2','SCG3','CHGB','NPY']if k in y]].copy()
 for k,sub in [('SCG',cg),('PRE',pre),('estructura',struct)]:
  inc=[a for a in sub if a in y]
  if len(inc):r[k]=y[inc].mean(axis=1)
 for a in ['VGF','CCK','APP','SST','TAC1']:
  for b in ['CCK','SCG','CHGB','SST','PRE','estructura','NPY']:
   if a!=b and a in r and b in r and b+'_'+a not in r:r[a+'_'+b]=r[a]-r[b]
 if 'VGF_CCK'in r:r['media_VGF_CCK']=(r.VGF+r.CCK)*.5
 return r
def describe(m,y,v,methods=('ambos','sin_tecnica','solo_lote','ambos_sin_edad')):
 z=panel(y)
 rows=[]
 for met in methods:
  for term,b,vars,df in model(m,z,met):
   for nk,e in vars.items():
    se=np.linalg.norm(e,axis=0)
    p=2*stats.t.sf(abs(b/se),df)
    delta=se*stats.t.ppf(.975,df);u=vars['HC3']
    rows.append(pd.DataFrame(dict(escala=v,metodo=met,term=term,error=nk,panel=z.columns,n=len(m),gl=df,b=b,ee=se,li=b-delta,ls=b+delta,p=p,omite_min=b-u.max(axis=0),omite_max=b-u.min(axis=0))))
 q=pd.concat(rows,ignore_index=True)
 q['holm_panel']=q.groupby(['metodo','error']).p.transform(holm)
 return q
def angle(m,y,term='media'):
 X,terms=full(m)
 w=terms[term]
 U=np.linalg.pinv(X)
 g=w@U;g/=np.linalg.norm(g)
 ref=linalg.null_space(X.T)
 Q=np.c_[g,ref]
 V=Q.T@y.to_numpy()
 assert np.allclose(Q.T@Q,np.eye(Q.shape[1]))
 i,j=indices(y.columns)
 norm=np.sqrt(norms(V.T@V,i,j,-1))
 scores=(V[0,i]-V[0,j])/norm
 # Verificación con las t del modelo completo.
 t,b,vars,df=next(r for r in model(m,y)if r[0]==term)
 M=vars['clasico']
 obs=(b[i]-b[j])/np.sqrt(norms(M.T@M,i,j,-1))
 assert abs(scores-obs/np.sqrt(df+obs**2)).max()<1.e-8
 return V,norm,scores,i,j
def rotate(m,y,B,seed):
 names=y.columns.to_numpy()
 V,norm,r,i,j=angle(m,y)
 idx=np.argsort(abs(r))[-16:]
 for a,b in [('CCK','VGF'),('CHGB','VGF'),('SCG2','VGF'),('SCG3','VGF'),('APP','SST')]:
  if a in names and b in names:idx=np.r_[idx,np.where((names[i]==a)&(names[j]==b))[0]]
 idx=np.unique(idx)
 rng=np.random.default_rng(seed)
 mx=[];num=np.zeros(len(idx),int)
 for z in range(0,B,320):
  u=rng.normal(size=(min(320,B-z),V.shape[0]))
  u/=np.linalg.norm(u,axis=1)[:,None]
  a=u@V;val=(a[:,i[idx]]-a[:,j[idx]])/norm[idx]
  num+=(abs(val)>=abs(r[idx])-1e-12).sum(axis=0)
  rr=largest(a,norm,i,j,block=2816)
  assert np.all(rr>=abs(val).max(axis=1)-1e-10)
  assert abs(rr[0]-np.max(abs((a[0,i]-a[0,j])/norm)))<1.e-9
  mx.extend(rr.tolist())
 mx=np.asarray(mx)
 n=(mx[:,None]>=abs(r[idx])-1.e-12).sum(axis=0)
 return pd.DataFrame(dict(a=names[i[idx]],b=names[j[idx]],term='media',r=r[idx],dim=V.shape[0],orden=stats.rankdata(-abs(r),method='min')[idx],pares=len(r),B=B,semilla=seed,bruto=num,p=(num+1)/(B+1),extremos=n,p_max=(n+1)/(B+1),p95=np.quantile(mx,.95),p99=np.quantile(mx,.99),sup_mc=stats.beta.ppf(.975,n+1,B-n))).sort_values('orden')

def nested_full(m,y,version):
 names=y.columns.to_numpy()
 # Los desplazamientos de canales son comunes entre lotes.
 # Un desplazamiento propio del lote que se reserva se anula por diferencia.
 H=tc(m)
 A=controls(m)
 rows=[]
 for lot in sorted(m.lote.unique()):
  keep=m.lote.ne(lot)
  train=m.loc[keep]
  test=m.loc[~keep]
  X,terms=full(train)
  K=np.linalg.pinv(X)
  V,norm,r,i,j=angle(train,y.loc[keep])
  assert np.allclose(tc(train)[:,-16:],H[keep,-16:])
  pos=[('seleccion',int(np.argmax(abs(r))))]
  for a,b in [('VGF','CCK'),('VGF','CHGB'),('SST','APP')]:
   ix=np.where(((names[i]==a)&(names[j]==b))|((names[i]==b)&(names[j]==a)))[0]
   if len(ix):pos.append((a+'_'+b,ix.item()))
  for key,sel in pos:
   a,b=names[i[sel]],names[j[sel]]
   if (key=='seleccion' and r[sel]<0)or(key!='seleccion' and not key.startswith(a+'_')):a,b=b,a
   user=y[a]-y[b]
   for tag,dd in [('elegido',user),('a',y[a]),('b_negativo',-y[b])]:
    bet=K@dd.loc[keep].to_numpy()
    apply=dd.loc[~keep].to_numpy()-A[~keep]@bet[4:6]-H[~keep,-16:]@bet[-16:]
    z=test.assign(evalua=apply)
    rates={};totals=[]
    for name,g in [('alta',1),('baja',0)]:
     u=z[z.alta.eq(g)]
     v=u.loc[u.sana.eq(1),'evalua'].values[:,None]-u.loc[u.sana.eq(0),'evalua'].values[None,:]
     assert len(v) and v.size>0
     totals.append(v.mean())
     rates[name]=v.mean()
     rates['pares_'+name]=v.size
     rates['aciertos_'+name]=int((v>0).sum())
     rates['empates_'+name]=int((v==0).sum())
    rows.append(dict(escala=version,lote=lot,criterio=key,parte=tag,a=a,b=b,n_entrena=len(train),n_prueba=len(test),orden=int(1+(abs(r)>abs(r[sel])).sum()),r_entrena=abs(r[sel]),media=np.mean(totals),**rates))
 return pd.DataFrame(rows)
def invariant(m,y,version,rng):
 n=tc(m)
 y1=y+n@rng.normal(size=(n.shape[1],y.shape[1]))*2
 _,_,r,_,_=angle(m,y)
 _,_,r1,_,_=angle(m,y1)
 t=nested_full(m,y,version)
 q=nested_full(m,y1,version)
 for nm in ['a','b','orden','aciertos_alta','aciertos_baja']:assert t[nm].equals(q[nm])
 dr=max(abs(r-r1))
 dm=abs(t[['alta','baja']]-q[['alta','baja']]).max().max()
 ds=0.
 for aa,bb in zip(model(m,y),model(m,y1)):
  for k in ['HC3','clasico']:ds=max(ds,abs(aa[2][k]-bb[2][k]).max())
  ds=max(ds,abs(aa[1]-bb[1]).max())
 assert max(dr,dm,ds)<1.e-9
 return t,dict(escala=version,parcial=dr,reserva=dm,efectos=ds)
def simulation(m,B=20000):
 rng=np.random.default_rng(216504)
 W=tc(m)
 gx=group(m)
 D=np.c_[gx,W[:,1:]]
 Y=rng.normal(size=(len(m),B))
 dy=W[:,1:]@(np.linalg.pinv(D)[4:]@Y)
 yy=Y-dy
 rows=[]
 base={}
 for name,y in [('crudo',Y),('procesado',yy)]:
  for met in ['ambos','solo_lote','sin_tecnica']:
   for term,b,v,df in model(m,pd.DataFrame(y),met):
    for typ,ee in v.items():
     se=np.linalg.norm(ee,axis=0)
     p=2*stats.t.sf(abs(b/se),df)
     if name=='crudo' and met=='ambos':base[term,typ]=p
     if name=='procesado'and met=='ambos':assert max(abs(base[term,typ]-p))<1e-10
     rows.append(dict(matriz=name,metodo=met,term=term,error=typ,B=B,nivel=(p<.05).mean(),nivel_01=(p<.01).mean(),t_desv=(b/se).std(),efecto_medio=b.mean()))
 return pd.DataFrame(rows)
def tablemain(m,ys,out,prefix='tecnica',B=19999):
 rr=[];cc=[];nm=[];checks=[]
 rng=np.random.default_rng(127560)
 for k,q in ys.items():
  rr.append(scans(m,q,k))
  cc.append(describe(m,q,k))
  t,row=invariant(m,q,k,rng)
  nm.append(t);checks.append(row)
 for key,v in [('ajustes',cc),('barrido',rr),('reserva',nm),('invariancia',[pd.DataFrame(checks)])]:
  save0(pd.concat(v,ignore_index=True),out,prefix+'_'+key)
 if B:
  print('Rotaciones del diseño completo',B,flush=True)
  rv=rotate(m,next(iter(ys.values())),B,129997)
  save0(rv,out,prefix+'_rotacion')
  return rv
def main(src,out,B=19999):
 m,x,f,a,b=loadq(src)
 d=matrix(a,b)
 g,z,_=group_public(m,x,f,d)
 slots=pd.get_dummies(g,dtype=float).drop(columns=['*']).sort_index(axis=1)
 slots/=slots.sum(axis=0)
 yy=x.copy();yy.columns=f.codigo
 complete=yy.loc[:,slots.index]
 y=complete@slots
 cy,_=prep(x,f,'media')
 r=ranks(m,dict(total=x,completas=complete,agregadas=y,extendidas=cy))
 save0(r,out,'tecnica_rango')
 s=simulation(m)
 save0(s,out,'tecnica_simulados')
 return tablemain(m,{'completa':y,'media':cy},out,B=B)
if __name__=='__main__':
 r=main([Path('fuentes'),Path('../resistencia19/literatura')],Path('res'))
 print(r[['a','b','r','orden','p_max']].head().to_string(index=False))
