from edimburgo import *
def permutacion(d,par,bloques,seed=19260259,nmc=199999):
 y=d.to_numpy(float);n=len(y)
 if par:
  x=np.ones(n);Y=y;k=2**(n-1)
  assert n<=22
 else:
  raise ValueError('Usar la variable diagnóstica')
 return comparar(Y,x,True,k,bloques,seed)
def comparar(y,x,par,k,blocks,seed=19260259):
 n=len(y);x=np.array(x,float);m=int(x.sum())
 if not par:y=y-y.mean(0);x=x-x.mean()
 Z=y/np.linalg.norm(y,axis=0)
 t=np.abs(x@Z)
 rng=np.random.default_rng(seed)
 ge=np.zeros(len(t));geb=ge.copy();geza=ge.copy()
 for start in range(0,k,4096):
  ix=np.arange(start,min(k,start+4096))
  if par:
   wx=1-2*((ix[:,None]>>np.arange(n))&1)
  else:
   v=np.argpartition(rng.random((len(ix),n)),m-1,axis=1)[:,:m]
   wx=np.zeros((len(ix),n));wx[np.arange(len(ix))[:,None],v]=1.
  z=np.abs(wx@Z)
  ge+=(z>=t-1.e-10).sum(0)
  geza+=(z.max(axis=1,keepdims=True)>=t-1.e-10).sum(0)
  for span in blocks:
   geb[span]+=(z[:,span].max(axis=1,keepdims=True)>=t[span]-1.e-10).sum(0)
 if not par:ge+=1;geb+=1;geza+=1
 den=k+int(not par)
 return pd.DataFrame(dict(p_perm=ge/den,p_max_radio=geb/den,p_max_total=geza/den,repeticiones=k,exacta=par))
def hacer():
 x,a=rawdata(True)
 states={r:features(a,r) for r in RAD}
 table=[];curves=[]
 for t in TESTS:
  keys=['K','Fpre','Fpost','P','Kpre','Kpost']
  z=[];rows=[]
  for r in RAD:
   v=states[r];u,par=contraste(v,t)
   z.append(u[keys].copy())
   for y in keys:
    rr=estimar(u,par,y)
    rows.append(dict(contraste=t,nm=100*r,y=y,**rr,**scale(rr)))
  d=pd.concat(z,axis=1);assert d.notna().all().all()
  slices=[slice(i,None,len(keys)) for i in range(len(keys))]
  if par:p=permutacion(d,par,slices)
  else:p=comparar(d.to_numpy(float),u.dx,False,199999,slices)
  curves.append(pd.concat([pd.DataFrame(rows),p],axis=1))
 s=pd.concat(curves,ignore_index=True)
 s['p_tres_curvas']=np.minimum(1.,3*s.p_max_radio);s['p_busqueda']=np.minimum(1.,3*s.p_max_total)
 out=s.loc[s.y.eq('K')&s.nm.eq(300)].copy()
 out['holm_perm']=holm(out.p_perm);out['holm']=holm(out.p)
 save(s,'edi_curvas');save(out,'edi_principal')
 print(report(out,'contraste n cambio cambio_li cambio_ls p holm p_perm holm_perm mismo_signo concordantes'))
if __name__=='__main__':hacer()
