from datos import *
def validar():
 model=np.load(out/'modelo.npz')
 genes=model['genes'];use=np.isin(e['genes'],genes)
 assert np.array_equal(e['genes'][use],genes)
 wt=model['peso'];outcomes=[]
 for coh,tag in [('mount','mount'),('kentucky','ken')]:
  dat=pd.read_csv(data/(coh+'.csv'))
  assert np.array_equal(dat.id,e['ids_'+tag])
  mat=e[tag][:,use].astype(float)
  # Recipient-platform standardization is independent of cognitive status.
  pred=standard(mat)@wt
  if tag=='mount':
   y=-dat.cdr.to_numpy()
   cov=['edad','mujer','braak','placas','ovillos','pmi','ph']
  else:
   y=dat.mmse.to_numpy()
   cov=['edad','mujer','braak','nft','pmi']
  c=design(dat,cov)
  r,p=partial(y,pred,c)
  df=len(y)-np.linalg.matrix_rank(c)-2
  ci=np.tanh(np.arctanh(r)+np.array([-1,1])*1.96/np.sqrt(df))
  ranks=dat[cov].rank()
  rr,pp=partial(stats.rankdata(y),stats.rankdata(pred),design(ranks,cov))
  drops=[]
  for j in range(len(y)):
   ix=np.arange(len(y))!=j
   drops.append(partial(y[ix],pred[ix],c[ix])[0])
  rng=np.random.default_rng(20261212)
  v=resid(c,pred);t=resid(c,y)
  ps=r_more=0
  perm=np.array([rng.permutation(t) for i in range(9999)]).T
  null=resid(c,perm)
  q=v@null/np.sqrt((v@v)*(null**2).sum(axis=0))
  pperm=(1+sum(abs(q)>=abs(r)))/10000
  outcomes.append(dict(cohorte=coh,n=len(y),genes=len(wt),r=r,li=ci[0],ls=ci[1],p=p,p_perm=pperm,r_rangos=rr,p_rangos=pp,omitir_min=min(drops),omitir_max=max(drops)))
  write(pd.DataFrame(dict(id=dat.id,valor=y,puntaje=pred,resultado_ajustado=t,puntaje_ajustado=v)),'externa_'+coh)
 ans=pd.DataFrame(outcomes);ans['holm']=adjust(ans.p);ans['holm_perm']=adjust(ans.p_perm)
 write(ans,'replica');print(ans.round(4).to_string(index=False))
if __name__=='__main__':validar()
