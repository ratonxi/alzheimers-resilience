from tau_pares import *
def exchange(a,blocks,B=99999,seed=61220001):
 rng=np.random.default_rng(seed)
 pairs=np.broadcast_to(np.arange(len(a),dtype=np.int16),(B+1,len(a))).copy()
 possible=1;nel=0;ng=0
 for ix in a.groupby(blocks,sort=False).indices.values():
  if len(ix)<2:continue
  possible*=factorial(len(ix))
  nel+=len(ix);ng+=1
  pairs[1:,ix]=rng.permuted(pairs[1:,ix],axis=1)
 return pairs,dict(n=len(a),grupos=ng,n_moviles=nel,espacio=str(possible),repeticiones=B)
def evaluate(vals):
 o=vals[0];v=vals[1:];m=v.mean();tol=1.e-10
 left=(1+np.sum(v<=o+tol))/len(vals)
 right=(1+np.sum(v>=o-tol))/len(vals)
 return dict(real=o,media=m,ventaja=o-m,centil_2p5=np.quantile(v,.025),centil_97p5=np.quantile(v,.975),
   cola_izquierda=left,cola_derecha=right,p_permutacion=min(1.,2.*min(left,right)))
def similarity():
 d0,m,p,Y,V,G,core=design()
 d=keymap(d0,'tubo')
 cols=heldset(p,m,G,d0,core)
 assert len(cols)==5422
 rows=[]
 a=d[d.uso&d.zona.eq('BA37')].set_index('persona')
 b=d[d.uso&d.zona.eq('BA6')].set_index('persona')
 commonix=a.index.intersection(b.index)
 a=a.loc[commonix];b=b.loc[commonix]
 assert (a.lote==b.lote).all() and (a.dx==b.dx).all()
 for use,z in [('todas',a),('mixtas',mix(a[a.alta]))]:
  order,info=exchange(z,['lote','dx'])
  move=(order!=order[0]).any(axis=0);ix=np.flatnonzero(move)
  assert len(ix)==info['n_moviles']
  norm=polish(Y[cols],d)
  for tag,val in [('mediana',norm),('GIS',G[cols])]:
   t=val.loc[d.uso].copy()
   t.index=pd.MultiIndex.from_frame(d.loc[d.uso,['persona','zona']])
   for std in [False,True]:
    xx=[]
    for reg in ['BA37','BA6']:
     x=t.xs(reg,level='zona').loc[z.index].to_numpy(dtype=float,copy=True)
     x-=x.mean(axis=0)
     if std:x/=x.std(axis=0)
     x-=x.mean(axis=1,keepdims=True)
     x/=np.linalg.norm(x,axis=1,keepdims=True)
     xx.append(x)
    cor=xx[0]@xx[1].T
    values=cor[ix[None,:],order[:,ix]].mean(axis=1)
    diag=np.diag(cor)[ix]
    opts=z.lote.to_numpy()[:,None]==z.lote.to_numpy()[None,:]
    opts&=z.dx.to_numpy()[:,None]==z.dx.to_numpy()[None,:]
    opts&=~np.eye(len(z),dtype=bool)
    alt=(opts[ix]*cor[ix]).sum(axis=1)/opts[ix].sum(axis=1)
    rows.append(dict(seleccion=use,metodo=tag,normalizado=int(std),p=len(cols),**info,**evaluate(values),
           otras=alt.mean(),superiores=(diag>alt).sum()))
 return pd.DataFrame(rows)
def cross(A,B,perms):
 # Columnwise Pearson r. Norms do not depend on permutations.
 Z=A-A.mean(axis=0);W=B-B.mean(axis=0)
 Z/=np.linalg.norm(Z,axis=0);W/=np.linalg.norm(W,axis=0)
 cross0=np.empty((len(perms),Z.shape[1]))
 for i in range(0,len(perms),2000):
  pv=perms[i:i+2000]
  cross0[i:i+len(pv)]=np.einsum('np,bnp->bp',Z,W[pv])
 return cross0
def gradients(A,B,perms):
 # Compare regression of Y1-Y2 on X1-X2 and Z1-Z2 controlling for diagnosis/plex.
 # As permutations fix both covariates, they commute with the residual operator.
 out=np.empty((len(perms),A.shape[1]-2,2))
 for i in range(0,len(perms),2500):
  pv=perms[i:i+2500]
  v=A[None,:,:]-B[pv]
  v=v[:,:,1:]-v[:,:,:1]*(np.einsum('bn,bnj->bj',v[:,:,0],v[:,:,1:])/np.sum(v[:,:,0]**2,axis=1)[:,None])[:,None,:]
  X=v[:,:,0];Z=v[:,:,1:]
  xy=np.einsum('bn,bnj->bj',X,Z)
  out[i:i+len(pv),:,0]=xy/np.sum(X**2,axis=1)[:,None]
  out[i:i+len(pv),:,1]=xy/(np.linalg.norm(X,axis=1)[:,None]*np.linalg.norm(Z,axis=1))
 return out
def permute():
 a,b,h=map(mix,pairs(common('Chicago')))
 order,info=exchange(a,['lote','dx'])
 x=covars(a,['lote','libre'])
 targets=['R_PRE','NRN1','PRE','R_AMPA','tau354','APP17solo','Tx','ABx','tau_cor','tau_neg']
 def raw(keys):return resid(a[keys].to_numpy(),x),resid(b[keys].to_numpy(),x)
 def one(u,v,how,names):
  t=cross(u,v,order)
  assert np.allclose(t[0],[np.corrcoef(u[:,i],v[:,i])[0,1] for i in range(t.shape[1])])
  return [dict(modelo=how,senal=k,**info,**evaluate(t[:,j])) for j,k in enumerate(names)]
 uu,vv=raw(targets)
 cr=one(uu,vv,'base',targets);extra=[]
 for m,tau,app in [('comun','tau354','APP17solo'),('dos','tau354','APPdentro'),('relativo','Tx','ABx'),('nucleo','tau_cor','ab_rel')]:
  k=targets[:4]
  u,v=raw([app,tau]+k)
  cs=one(resid(u[:,2:],u[:,:2]),resid(v[:,2:],v[:,:2]),m,k);cr+=cs
  t=gradients(u,v,order)
  for j,signal in enumerate(k):
   z=fit_block(h,['libre',app],[signal],key=tau)[0]
   assert np.allclose(t[0,j],[z['b'],z['r']])
   for i,f in enumerate(['pendiente','r']):
    extra.append(dict(modelo=m,senal=signal,estadistico=f,**info,**evaluate(t[:,j,i])))
 c=pd.DataFrame(cr);r=pd.DataFrame(extra)
 return c,r
if __name__=='__main__':
 t=similarity();save(t,'tau_similitud')
 c,r=permute()
 for k,a in [('cruzada',c),('barajar',r)]:save(a,'tau_'+k)
 print(report(t,'seleccion metodo normalizado n n_moviles real media otras superiores p_permutacion',5))
 print(report(c[c.modelo.isin(['comun','base'])],'modelo senal real media p_permutacion',5))
 print(report(r[r.senal.eq('R_PRE')],'modelo senal estadistico real media centil_2p5 centil_97p5 p_permutacion',5))
