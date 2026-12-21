from pv_sub_juntas import *
from itertools import combinations as choose
def stratum(y,v):
 # La contribución al coeficiente de grupo se deja sin dividir hasta sumar todos los estratos.
 n,b=y.shape;m=int(v.sum())
 assert 0<m<n
 r=y-y.mean(axis=0)
 cc=list(choose(range(n),min(m,n-m)))
 cand=np.asarray(cc,int)
 signs=1. if m<=n-m else -1.
 res=signs*r[cand].sum(axis=1)
 obs=np.dot(v,r);den=m*(n-m)/n
 assert np.any(np.linalg.norm(res-obs,axis=1)<1.e-8)
 assert np.allclose(res.mean(axis=0),0.,atol=1.e-8)
 return res,obs,den
def exact(y,v,d,split):
 labels=d.groupby(split,sort=True).indices
 L=[];val=0.;den=0.
 for sel in labels.values():
  x,q,p=stratum(y[sel],v[sel])
  val+=q;den+=p;L.append(x)
 val/=den
 a,b=np.zeros((1,len(val))),np.zeros((1,len(val)))
 for x in sorted(L,key=len,reverse=True):
  if len(a)>len(b):b,a=a,b
  a=(a[:,None,:]+x[None,:,:]/den).reshape(-1,len(val))
 ns=len(a)*len(b)
 assert np.allclose(val,np.linalg.lstsq(np.c_[v,pd.get_dummies(d[split].astype(str).agg('_'.join,axis=1),dtype=float)],y,rcond=None)[0][0])
 out=[]
 for j,obs in enumerate(val):
  u=np.sort(a[:,j]);t=b[:,j]
  cut=abs(obs)-1.e-10
  cnt=int(np.searchsorted(u,-cut-t,side='right').sum()+(len(u)-np.searchsorted(u,cut-t,side='left')).sum())if cut>0 else ns
  assert 0<cnt<=ns
  if ns<=450000:assert cnt==np.sum(np.abs(u[None,:]+t[:,None])>=cut)
  out.append(dict(media=obs,p=cnt/ns,cambios=ns,cola=cnt,grupos=len(labels)))
 return out
def differential(db,g,x):
 results=[]
 for k,(X,s)in db.items():
  if k!='Neuron':continue
  sub=s[s.area.isin(['D','W'])]
  z=X.loc[sub.index].dropna(axis=1)
  assert len(z)==33 and not sub.duplicated(['tipo','etapa','id']).any()
  xx=x.loc[x.index.intersection(z.columns)];sel=xx.pmax<.05
  ref=pd.DataFrame({'media_50':sel/sel.sum()-(~sel)/(~sel).sum(),'perfil_local':normalized(xx.b)},index=xx.index)
  ww=main_weights(g.loc[g.index.intersection(z.columns)])
  allw=ww[[h for h in PRIM if h in ww]]
  scores=pd.concat([z[allw.index]@allw,z[xx.index]@ref],axis=1)
  for tag in ['ambos','5xFAD','NLGF']:
   q=sub if tag=='ambos' else sub[sub.tipo.isin([tag,'WT'])]
   v=(q.area=='D').astype(float).values
   for split in [['etapa','Sex'],['etapa']]:
    data=scores.loc[q.index]
    res=exact(data.values,v,q,split)
    for col,ob in zip(scores,res):
     study={'grupo':tag,'estratos':'_'.join(split),'perfil':col,'n0':int(sum(1-v)),'n1':int(sum(v)),'total':len(allw) if col in allw else len(xx),'seleccion':int(sel.sum()) if col=='media_50'else np.nan}
     results.append(dict(**study,**ob))
 return pd.DataFrame(results)
def check_screen(db,x):
 # Enumerar conjuntos con el primer animal fijo y sumar dos bloques en vez de un producto matricial completo.
 diff,groups,ss=pairs(db)
 keep=diff.dropna(axis=1).columns
 assert set(keep)==set(x.index)
 d=diff[keep].to_numpy()
 tcls=db['Neuron'];Z=tcls[0][keep];m=tcls[1]
 # Normalizar por cuantiles usando únicamente los 34 recortes de las 17 parejas.
 lbl=m[m.area.isin(['D','P'])].groupby(['tipo','etapa','id']).filter(lambda f:len(f)==2)
 q=Z.loc[lbl.index];assert len(q)==34 and np.isfinite(q.values).all()
 med=np.sort(q.values,axis=1).mean(axis=0)
 def ties(v):
  _,ind,counts=np.unique(v,return_inverse=True,return_counts=True)
  return (np.add.reduceat(med,np.cumsum(counts)-counts)/counts)[ind]
 q.iloc[:,:]=np.array([ties(v)for v in q.to_numpy()])
 q2=Z.copy();q2.loc[q.index]=q
 dd,groups2,ss2=pairs({'Neuron':(q2,m)})
 assert ss2.id.equals(ss.id) and (groups==groups2).all()
 results=[];summ=[]
 S=signs(8)
 for method,D in [('mediana',d-np.median(d,axis=1,keepdims=True)),('media',d-d.mean(1,keepdims=True)),('sin',d),('cuantil',dd[keep].to_numpy())]:
  norm=np.linalg.norm(D,axis=0)[None,:];V=np.divide(D,norm,where=norm>0,out=np.zeros_like(D))
  v=np.abs(np.sum(V,axis=0))
  A=S@V[1:9]+V[0];B=S@V[9:]
  upper=np.full((256,256),-np.inf)
  for i in range(0,len(V.T),160):
   p=A[:,None,i:i+160]+B[None,:,i:i+160]
   upper=np.maximum(upper,np.maximum(p.max(axis=2),-p.min(axis=2)))
  assert np.isfinite(upper).all()
  r=np.sort(upper.ravel())
  p=(len(r)-np.searchsorted(r,v-1.e-10))/len(r)
  hit=p<.05
  if method=='mediana':
   assert np.allclose(p,x.loc[keep,'pmax'],atol=1.e-11,rtol=0.)
   assert np.allclose(D.mean(axis=0),x.loc[keep,'b'])
  sel=x.loc[keep,'pmax'].to_numpy()<.05
  summ.append(dict(metodo=method,genes=len(p),invariantes=(norm==0).sum(),repetidos=(hit&sel).sum(),n=hit.sum(),positivos=np.sum(hit&(D.mean(axis=0)>0)),negativos=np.sum(hit&(D.mean(axis=0)<0)),mismos=np.sum(sel&(D.mean(axis=0)>0))))
  results.append(pd.DataFrame(dict(metodo=method,gen=keep,b=D.mean(axis=0),neg=(D<0).sum(axis=0),pmax=p,primario=sel)))
 return pd.DataFrame(summ),pd.concat(results,ignore_index=True)
def go():
 db,ls=lcm()
 d,o,c,raw=read();idx,Z=clean(d);g=profile(idx,Z,o)
 x=pd.read_csv('res/pv_sub_union_genes.tsv',sep='\t').set_index('gen')
 h=differential(db,g,x)
 t=(h.grupo=='ambos')&(h.estratos=='etapa_Sex')&h.perfil.isin(PRIM)
 h.loc[t,'holm10']=holm(np.r_[h.loc[t,'p'],np.ones(10-t.sum())])[:t.sum()]
 h['holm_todo']=holm(h.p)
 print(h.loc[(h.grupo=='ambos')&(h.estratos=='etapa_Sex')].round(5).to_string(index=False),flush=True)
 a,z=check_screen(db,x)
 print(a.to_string(index=False),flush=True)
 for name,f in dict(distal=h,replica=a,alternativas=z).items():f.to_csv('res/pv_sub_'+name+'.tsv',sep='\t',float_format='%.12g',lineterminator='\n',index=False)
if __name__=='__main__':go()
