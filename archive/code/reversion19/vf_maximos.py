"""VGF y CCK en las formas completas. Las selecciones se evalúan también fuera del lote."""
from vf_comprobar import *
from vf_pares import indices
from scipy.spatial.distance import pdist
def matrixpairs(y):
 n=y.shape[1];i,j=np.triu_indices(n,1)
 r=pdist(np.ascontiguousarray(y.T))
 assert r.min()>1e-8
 return i,j,r
def largest(X,rv,ix,jx,block=1024):
 # Se divide el conjunto de índices para limitar la memoria.
 best=np.zeros(len(X))
 for start in range(0,len(ix),block):
  sl=slice(start,start+block)
  dot=X[:,ix[sl]]-X[:,jx[sl]]
  val=np.max(np.abs(dot)/rv[None,sl],axis=1)
  best=np.maximum(best,val)
 return best
def pearson(m,y,names):
 X,A=design(m,'conjunta')
 U=np.linalg.qr(A,mode='reduced')[0]
 yr=project(y,U)
 e=project(X,U);e/=np.linalg.norm(e)
 i,j,r=matrixpairs(yr)
 est=e@yr
 rv=(est[i]-est[j])/r
 return rv,i,j,r,U,yr,est,e,X
def maxp(m,y,rep,seed=129980):
 names=y.columns.to_numpy()
 rv,i,j,r,U,yr,est,e,X=pearson(m,y.to_numpy(),names)
 k=np.argmax(abs(rv))
 assert np.isclose(abs(rv[k]),abs(np.corrcoef(yr[:,i[k]]-yr[:,j[k]],e)[0,1]))
 keep=np.argsort(abs(rv))[-10:]
 canon=[('CCK','VGF'),('CHGB','VGF'),('SCG2','VGF'),('SCG3','VGF'),('CCK','SST'),('CCK','TAC1')]
 keep=np.unique(np.r_[keep,[np.flatnonzero((names[i]==a)&(names[j]==b)).item()for a,b in canon]])
 blocks=list(m.groupby(['alta','lote'],sort=True).indices.values())
 rng=np.random.default_rng(seed);freq=np.zeros(len(keep),int);all0=[]
 for t in range(0,rep,384):
  b=min(384,rep-t)
  z=np.broadcast_to(X,(b,len(X))).copy()
  for v in blocks:z[:,v]=X[v[np.argsort(rng.random((b,len(v))),axis=1)]]
  vv=project(z.T,U).T
  vv/=np.linalg.norm(vv,axis=1)[:,None]
  xt=vv@yr
  rd=(xt[:,i[keep]]-xt[:,j[keep]])/r[keep][None,:]
  freq+=(abs(rd)>=abs(rv[keep])-1.e-12).sum(axis=0)
  rr=largest(xt,r,i,j,block=2304)
  if t==0:
   for jj in [0,b-1]:
    assert abs(np.max(np.abs((xt[jj,i]-xt[jj,j])/r))-rr[jj])<1.e-10
  assert (rr>=np.max(abs(rd),axis=1)-1e-12).all()
  all0.extend(rr.tolist())
 mmax=np.array(all0)
 mx=(mmax[:,None]>=abs(rv[keep])-1.e-12).sum(axis=0)
 result=pd.DataFrame(dict(a=names[i[keep]],b=names[j[keep]],r=rv[keep],orden=stats.rankdata(-abs(rv),method='min')[keep],pares=len(i),B=rep,semilla=seed,bruto=freq,p=(freq+1)/(rep+1),extremos=mx,p_max=(mx+1)/(rep+1),p95=np.quantile(mmax,.95),p99=np.quantile(mmax,.99),p999=np.quantile(mmax,.999),error_sup=stats.beta.ppf(.975,mx+1,rep-mx)))
 return result.sort_values('orden')
def nested(m,y):
 rows=[];names=y.columns.to_numpy();kk=0
 for lot in sorted(m.lote.unique()):
  train=m.loc[m.lote.ne(lot)]
  hold=m.loc[m.lote.eq(lot)]
  rv,i,j,r,U,yr,est,e,X=pearson(train,y.loc[train.index].to_numpy(),names)
  loc=np.flatnonzero((names[i]=='CCK')&(names[j]=='VGF')).item()
  for key,sel in [('elegido',np.argmax(abs(rv))),('hipotesis',loc)]:
   a,b=names[i[sel]],names[j[sel]]
   if rv[sel]<0:a,b=b,a
   if key=='hipotesis':a,b='VGF','CCK'
   d=y[a]-y[b]
   raw=d.loc[hold.index].groupby(hold.clase).mean()
   hi=raw.Resilient-raw.Dementia
   lo=raw.Control-raw.Frail
   # Edad y sexo se estiman solo en los lotes de entrenamiento.
   c=pd.concat([train[['edad','mujer','alta','sana']],pd.get_dummies(train.lote,dtype=float)],axis=1)
   bet=np.linalg.lstsq(c.to_numpy(float),d.loc[train.index].values,rcond=None)[0]
   vv=d.loc[hold.index]-hold[['edad','mujer']]@bet[:2]
   hh=vv.groupby(hold.clase).mean()
   hi1=hh.Resilient-hh.Dementia
   lo1=hh.Control-hh.Frail
   rows.append(dict(lote=lot,criterio=key,primero=a,segundo=b,n_entrena=len(train),n_prueba=len(hold),puesto=int(stats.rankdata(-abs(rv),method='min')[sel]),r_entrena=abs(rv[sel]),alta=hi,baja=lo,media=(hi+lo)/2.,ajustada_alta=hi1,ajustada_baja=lo1,ajustada_media=(hi1+lo1)/2.))
 return pd.DataFrame(rows)
def removefrag(m,x,f,d):
 panels=[];des=[]
 for key,mask in [('completa',f.n.eq(102)),('media',f.publicada),('todos',f.gen.notna())]:
  gens=['VGF','CCK','SCG2','SCG3','SST','CHGB','NPY','TAC1']
  q=x.loc[:,mask&f.gen.isin(gens)]
  y=q.T.groupby(f.gen).mean().T
  k=y.copy()
  k['SCG']=.5*(y.SCG2+y.SCG3)
  for g in ['CCK','SCG','CHGB','SST','TAC1','NPY']:k['VGF_'+g]=k.VGF-k[g]
  k['CCK_SCG']=k.CCK-k.SCG
  k['CCK_CHGB']=k.CCK-k.CHGB
  for s in ['alta','baja','interaccion','conjunta']:
   panels.append(calc(m,k,s).assign(term=s,escala=key))
  des.append(k[['VGF_CCK','VGF_CHGB','CCK_SCG']].assign(escala=key))
 a=f.index[f.gen.eq('VGF')&f.n.eq(102)]
 b=f.index[f.gen.eq('CCK')&f.n.eq(102)]
 assert len(a)==len(b)==14
 V=x[a].mean(axis=1);C=x[b].mean(axis=1)
 tab={};meta=[]
 def put(s,v,tag,k=0):
  assert s not in tab
  tab[s]=v;meta.append(dict(panel=s,modo=tag,k=k))
 for u in a:
  put('sin_'+f.id_pub[u],(V*len(a)-x[u])/(len(a)-1)-C,'fuera_VGF')
  for j in b:put(f.id_pub[u]+'-'+f.id_pub[j],x[u]-x[j],'pareja')
 for u in b:put('sin_'+f.id_pub[u],V-(C*len(b)-x[u])/(len(b)-1),'fuera_CCK')
 for nm,p in [('longitud',f.aa),('marcaje',f['mod'].str.count('TMTpro')),('psm',pd.to_numeric(f.psm,errors='coerce'))]:
  for side in ['inferior','superior']:
   va=p.loc[a].sort_values(kind='stable')
   ca=p.loc[b].sort_values(kind='stable')
   sa=va.iloc[:7] if side=='inferior'else va.iloc[7:]
   sb=ca.iloc[:7] if side=='inferior'else ca.iloc[7:]
   put(nm+'_'+side,x[sa.index].mean(axis=1)-x[sb.index].mean(axis=1),'mitad_orden',7)
 rng=np.random.default_rng(325890)
 for i in range(1000):
  s=rng.permutation(a)[:7]
  t=rng.permutation(b)[:7]
  put('grupo_'+str(i),x[s].mean(axis=1)-x[t].mean(axis=1),'mitad_aleatoria',7)
 gr=pd.DataFrame(tab)
 frag=[]
 for s in TERMS:
  z=calc(m,gr,s).merge(pd.DataFrame(meta),on='panel',validate='1:1')
  z['bh_grupo']=z.groupby('modo').p.transform(bh)
  frag.append(z.assign(term=s))
 a=pd.concat(des)
 return pd.concat(panels),pd.concat(frag),a
def runc(src,inputs,out,N=19999):
 m,x,f,d,ref,ext=own(src,inputs)
 groups=f.loc[f.unica&f.n.eq(102),'gen']
 y=x[groups.index].T.groupby(groups).mean().T
 assert y.shape==(102,409)
 panels,frag,descriptor=removefrag(m,x,f,d)
 save0(panels,out,'cck_formas_compara')
 save0(frag,out,'cck_formas_omite')
 ss=[];u=[];k=[]
 g=addscale(x,f,ext,ref,'media')
 for key in ['completa','media','todos']:
  h=descriptor[descriptor.escala==key].drop(columns='escala')
  # Se reutilizan funciones del panel cambiando solo la lista declarada de columnas de interés.
  import vf_comprobar
  viejas=vf_comprobar.focus
  try:
   vf_comprobar.focus=h.columns.tolist()
   ss.append(robustness(m,x,f,g,h,key))
   u.append(lot(m,h,key))
   for term in TERMS:k.append(perm(m,h,term,N).assign(escala=key))
  finally:vf_comprobar.focus=viejas
 save0(pd.concat(ss),out,'cck_formas_ajustes')
 save0(pd.concat(k),out,'cck_formas_perm')
 for name,group in zip(['sin_lote','por_lote','sin_canal'],zip(*u)):
  save0(pd.concat(group,ignore_index=True),out,'cck_formas_'+name)
 save0(nested(m,y),out,'cck_formas_reserva')
 print('permutaciones del barrido con',N,flush=True)
 a=maxp(m,y,N)
 save0(a,out,'cck_formas_maximos')
 return a
if __name__=='__main__':
 a=runc([Path('fuentes'),Path('../resistencia19/literatura')],Path('.'),Path('res'))
 print(a[['a','b','r','orden','p_max']].head().to_string(index=False))
