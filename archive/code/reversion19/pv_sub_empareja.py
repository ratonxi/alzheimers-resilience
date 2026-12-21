from pv_sub_especifico import *
from scipy.sparse import csr_matrix
def draw(X,n,controls,seed,nn):
 # Las primeras filas son las proteínas diana. Muestra emparejada sin reposición y condicionada a la exclusión de la selección.
 rng=np.random.default_rng(seed)
 Z=X.to_numpy()
 I=np.arange(n)
 assert len(controls)>=3*n and not np.isin(controls,I).any()
 diff=cdist(Z[I],Z[controls])
 choices=controls[np.argsort(diff,axis=1)[:,:nn]]
 nc=len(choices[0])
 nums=np.full((19999,n),-1,int)
 # Usar el número variable de vecinos libres entre los nn más próximos. n no supera nn.
 order=np.argsort(np.sort(diff,axis=1)[:,nc-1])[::-1]
 assert n<=nc
 for col in order:
  a=choices[col]
  # Comparación con todos los seleccionados ya atendidos.
  inv=np.full(len(X)+2,-1,int)
  inv[a]=np.arange(nc)
  c=inv[nums]
  w=np.ones((len(nums),nc+1),bool)
  w[np.arange(len(nums))[:,None],c]=False
  w=w[:,:nc]
  q=rng.random(len(nums))
  idx=(np.cumsum(w,axis=1)>w.sum(axis=1)[:,None]*q[:,None]).argmax(axis=1)
  nums[:,col]=a[idx]
 assert np.all(np.diff(np.sort(nums,axis=1),axis=1)>0)
 assert np.min(nums)>=n
 return nums
def controls_(j,A,B,extra,name,sel,year,settings,seed):
 mask=j.index.isin(sel)
 if mask.sum()<2:return []
 # Descriptores calculados sin usar el signo de las diferencias.
 mixed=(A[j.index]+B[j.index])/2.
 p=pd.DataFrame(dict(senal=mixed.mean(),disp=mixed.std()))
 out=[]
 for label,feat,nn in settings:
  f=p.join(feat,how='left')if feat is not None else p
  f=f.dropna()
  target=f.index[f.index.isin(sel)]
  if len(target)<2:continue
  pool=f.index[~f.index.isin(sel)&~f.index.isin(j.index[j.elegida])]
  if len(pool)<len(target)*3:continue
  use=target.append(pool)
  Z=f.loc[use];Z=(Z-Z.mean())/Z.std()
  assert np.isfinite(Z).all().all()
  n=len(target)
  d=(A[use]-B[use]).to_numpy();bg=d[:,n:].mean(axis=1)
  sel_delta=d[:,:n].mean(axis=1)-bg
  nchoose=np.arange(n,len(Z))
  panels=draw(Z,n,nchoose,seed,nn)
  v=csr_matrix((np.full(panels.size,1./n),(np.repeat(np.arange(len(panels)),n),panels.ravel())),shape=(len(panels),len(use)))
  y=(v@d.T-bg[None,:])*(len(pool)/(len(pool)-n))
  # Los controles se comparan con el resto del fondo, excluyendo los propios marcadores.
  assert np.allclose(y.mean(1),(v@d.mean(axis=0)-bg.mean())*(len(pool)/(len(pool)-n)))
  deviation=(v@Z.to_numpy())-Z.iloc[:n].mean().to_numpy()
  b=y.mean(axis=1);sz=np.mean(sel_delta)
  zz=b/np.maximum(y.std(axis=1,ddof=1),1.e-10)
  obs=sz/np.std(sel_delta,ddof=1)
  sign=(y>0).sum(axis=1);sign0=np.sum(sel_delta>0)
  row=dict(serie=year,seleccion=name,criterio=label,vecinos=nn,n=len(A),dianas=n,fondo=len(pool),paneles=len(panels),seed=seed,media=sz,pct=100*np.expm1(sz*np.log(2)),z=obs,positivos=sign0,supera_media=int(np.sum(b>=sz-1.e-10)),supera_estandar=int(np.sum(zz>=obs-1.e-10)),supera_signos=int(np.sum(sign>=sign0)),supera_dos=int(np.sum((b>=sz-1e-10)&(zz>=obs-1.e-10))),mediana=np.median(b),p05=np.quantile(b,.05),p95=np.quantile(b,.95),maximo=b.max(),diferencia_max=np.max(abs(deviation.mean(axis=0))),genes=' '.join(target))
  out.append(row)
 return out
def go():
 u=location();an=upan()
 k,maps=extras()
 sets=[('senal',None,30),('senal_alt',None,60),('longitud_membrana',an[['ln_aa','tm']].astype(float),30),('organelo',an[['ln_aa','tm','endo','lyso']].astype(float),30)]
 for tag,ref in maps.items():sets.append((tag,ref,30))
 vals=[]
 for yr in YEARS:
  d,A,B=plprep(yr,'placas')
  j=u.loc[u.index.intersection(A.columns)]
  v=j[j.controles]
  for count,(label,w) in enumerate([('media_50',j),('comunes',v),('sin4',j[~j.index.isin(Q4)]),('comun_sin4',v[~v.index.isin(Q4)])]):
   sel=w.index[w.elegida]
   out=controls_(w,A,B,k,label,sel,yr,sets,yr*1700+127*count)
   vals+=out
   q=pd.DataFrame(out)
   if count==0:print(yr,q[['criterio','dianas','n','pct','supera_media','supera_estandar','supera_signos','diferencia_max']].round(5).to_string(index=False),flush=True)
 a=pd.DataFrame(vals)
 q=tab('pv_sub_control_sitio')
 j=a[a.criterio=='senal'].merge(q.query("metodo=='cruda'"),left_on=['serie','seleccion'],right_on=['serie','medida'])
 assert len(j)==12 and np.allclose(j.b,j.media)
 save(a,'pv_sub_controles_paneles')
if __name__=='__main__':go()
