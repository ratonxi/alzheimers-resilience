from ca1_caidas import *
from ca1_senal import detalle_lee
from scipy.spatial.distance import cdist
def mat(td):
 a=triplet(td,'all')
 q=[detalle_lee(p) for p in td.path]
 n=a[0]['n'];centro=np.c_[a[0]['center_x'],a[0]['center_y']]
 ms=[make(v) for v in a]
 counts=np.stack([coord(m)[1] for m in ms])
 d=np.array([m['duration'] for m in ms])
 finite=np.isfinite(centro).all(1)
 keep=a[0]['label']!=''
 assert (finite|~keep).all()
 ok=(counts.sum(0)>0)&finite
 xfs={k:np.stack([v[k] for v in q]) for k in q[0]}
 xfs['eventos']=(counts+.5)/d[:,None]
 xfs['ruido_rel']=xfs['C_r99']/np.maximum(xfs['residual_hf'],1e-10)
 for k,x in xfs.items():
  if k.endswith('base'):continue
  # Suelo solo para trazas constantes en controles técnicos.
  lo=np.nanmedian(np.abs(x[:,keep]))*1e-4
  xfs[k]=np.log(np.maximum(x,max(1e-10,lo)))
 return a,centro,ms,counts,d,ok,keep,xfs
def nb(c,I,J,k=4,lim=0.):
 d=cdist(c[I],c[J])
 d[(d<lim)|(I[:,None]==J[None,:])]=np.inf
 assert d.shape[1]>=k
 z=np.argsort(d,axis=1)[:,:k]
 return J[z],np.take_along_axis(d,z,axis=1)
def spans(x):
 return {'largo':x[2]-x[0],'caida':.5*(x[0]+x[2])-x[1]}
def rho(x,y):
 use=np.isfinite(x+y)
 if use.sum()<4 or np.ptp(x[use])<1e-12 or np.ptp(y[use])<1e-12:return np.nan
 return stats.spearmanr(x[use],y[use]).statistic
def quality(xf,I,adj,c):
 res=[]
 for mod,x in spans(xf['eventos']).items():
  for k,v in xf.items():
   if k=='eventos':continue
   u=spans(v)[mod]
   ctrl=np.isfinite(x[I]+u[I])
   if ctrl.sum()<5:continue
   y=x[I][ctrl];z=u[I][ctrl]
   for ref,u0 in [('misma',z),('vecinas',np.nanmean(u[adj[ctrl]],axis=1))]:
    res.append(dict(cambio=mod,lectura=k,referencia=ref,n=len(z),r=rho(y,u0)))
 return res
def blockperm(y,ind,ref,rng,nrep=999,same=True,labels=None):
 base=np.arange(len(y))
 if labels is None:labels=np.zeros_like(base)
 ord0=np.argsort(np.argsort(labels))
 obs=rho(ref,y[ind].mean(1));assert np.isfinite(obs)
 # Permutar valores entre posiciones, conservando el grafo espacial.
 v=stats.rankdata(ref);v=(v-v.mean())/v.std()
 R=[]
 for j in range(0,nrep,30):
  n=min(nrep-j,30)
  perm=np.argsort(labels[None,:]+rng.random((n,len(y))),axis=1)[:,ord0]
  z=y[perm]
  pred=stats.rankdata(z[:,ind].mean(axis=-1),axis=1)
  if same:
   target=v[perm]
  else:target=v[None,:]
  R.extend((np.mean(target*pred,axis=1)/np.std(pred,axis=1)).tolist())
 return np.array(R)
def localadjust(x,X0,I,adj,counts,d):
 # Sensibilidad. Restar por día el cambio local relativo al promedio de las células aceptadas. No se toca la tasa original en la tabla de referencia.
 z=x[:,adj].mean(axis=2)
 a=z-z.mean(0)
 b=x[:,X0].mean(1)
 a-=b[:,None]-b.mean()
 norm=(counts[:,I]/d[:,None])*np.exp(-a)
 assert norm.shape==(3,len(I))
 orig=motivos(counts[:,I],d)['valle10']
 g=motivos(norm,np.ones(3))['valle']&(counts[0,I]>=10)&(counts[2,I]>=10)
 return dict(todas=len(I),real=int(orig.sum()),ajustada=int(g.sum()),siguen=int((orig&g).sum()),nuevas=int((~orig&g).sum()))
def main():
 d=tabla();start=time.time()
 obs=[];qual=[];sens=[];null=[];nulls={};qcs=[]
 for ii,(animal,td) in enumerate(d.groupby('raton')):
  row=mkbase(td.iloc[0]);a,c,ms,ct,dur,ok,keep,xf=mat(td)
  rng=np.random.default_rng(726365+ii)
  I=np.flatnonzero(keep);J0=np.flatnonzero(~keep&ok)
  qcs.append(row|dict(cel=len(I),rechaza=len(J0),fusion=a[0]['merge'][I].sum(),fuera=np.sum(~ok&keep)))
  for name,J,rad,k in [('ret',I,0.,4),('desc',J0,12.,4),('ret12',I,12.,4),('ret20',I,20.,4),('desc20',J0,20.,4),('una',I,0.,1),('doce',I,0.,12)]:
   if len(J)<k:continue
   ix,b=nb(c,I,J,k,rad)
   assert np.isfinite(b).all(),(animal,name,np.sum(~np.isfinite(b)))
   if name=='ret':qual.extend(row|z for z in quality(xf,I,ix,c))
   B=xf['eventos']
   sens.append(row|dict(modo=name)|localadjust(B,J,I,ix,ct,dur))
   for mod,x in spans(B).items():
    y=x[I];pred=x[ix].mean(1)
    if name.startswith('desc'):base=np.repeat(x[J].mean(),len(I))
    else:base=(y.sum()-y)/(len(y)-1)
    gain=1-np.mean((y-pred)**2)/np.mean((y-base)**2)
    S=np.column_stack([np.ones(len(I)),st(c[I])])
    xres=y-S@np.linalg.pinv(S)@y;pres=pred-S@np.linalg.pinv(S)@pred
    U=np.column_stack([np.ones(len(I)),np.log1p(ct[:,I].sum(0)),a[0]['area'][I],a[0]['snr'][I]])
    u=y-U@np.linalg.pinv(U)@y;v=pred-U@np.linalg.pinv(U)@pred
    obs.append(row|dict(cambio=mod,modo=name,n=len(I),dist_med=np.median(b),dist_max=np.max(b),ganancia=gain,r=rho(y,pred),r_lugar=rho(xres,pres),
     r_nivel=rho(u,v),r_pearson=np.corrcoef(y,pred)[0,1],b=np.polyfit(pred,y,1)[0]))
    if name not in ['ret','desc']:continue
    for how in ['todas','tasa']:
     labels=None
     if how=='tasa':labels=np.argsort(np.argsort(ct[:,J].sum(0)))*4//len(J)
     pp=blockperm(x[J],np.searchsorted(J,ix),y,rng,same=(name=='ret'),labels=labels)
     nulls.setdefault((mod,name,how),[]).append(pp)
  print(ii,round(time.time()-start,1),flush=True)
 a=pd.DataFrame(obs)
 h=[]
 for (mod,name),w in a.groupby(['cambio','modo']):
  r=prueba(w.r)
  h.append(dict(cambio=mod,modo=name,ncel=w.n.sum(),dist=w.dist_med.mean(),media_gain=w.ganancia.mean(),mediana_gain=w.ganancia.median(),r_lugar=w.r_lugar.mean(),r_nivel=w.r_nivel.mean(),**r))
  if name not in ['ret','desc']:continue
  for how in ['todas','tasa']:
   m=np.mean(nulls[(mod,name,how)],axis=0)
   null.append(dict(cambio=mod,modo=name,perm=how,medida=w.r.mean(),media=m.mean(),li=np.quantile(m,.025),ls=np.quantile(m,.975),p_mas=(np.sum(m>=w.r.mean())+1)/(len(m)+1),p_menos=(np.sum(m<=w.r.mean())+1)/(len(m)+1)))
 t=pd.DataFrame(h)
 i=t.modo.isin(['ret','desc']);assert i.sum()==4 and (t.n==21).all()
 t.loc[i,'holm4']=holm(t.loc[i,'p_media'])
 print(t[i][['cambio','modo','media','mediana','pos','holm4','dist','media_gain','r_lugar','r_nivel']].round(5).to_string(index=False))
 for w,n in [(obs,'vecinos'),(qual,'optica'),(sens,'corrige'),(null,'vecperm'),(t,'vecprueba'),(qcs,'vecqc')]:save(w,'ca1_'+n)
if __name__=='__main__':main()
