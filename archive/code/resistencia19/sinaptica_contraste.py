from fraccion_sinaptica import *
from chicago_predecir import fit_small,trainz,folds
def scanall(d,raw):
 pool=[]
 refs=read(R/'sinaptica_ajustes.tsv')
 for code,(t,U,good,A) in raw.items():
  F=zscore(U[:,good])
  Z=t.loc[good].reset_index(drop=True)
  for label,f in blocks(d):
   H,df=proj(conf(f));X=H@F[f.index];Y=H@f.cog.to_numpy()
   r=unorm(X).T@unorm(Y)
   w=X/(X*X).sum(axis=0)
   beta=w.T@Y
   e=Y[:,None]-X*beta[None,:]
   den=np.diag(H)[:,None]-w*X
   assert np.min(den)>1e-10
   se=np.sqrt(((e*w/den)**2).sum(axis=0))
   p=2*stats.t.sf(np.abs(beta/se),df-1);q=bh(p)
   results=Z.assign(fuente=code,muestra=label,n=len(f),beta=beta,r=r,p=p,q=q,puesto=pd.Series(p).rank(method='min').astype(int))
   for k in MAIN:
    a=results[results.GeneName==k]
    if len(a)!=1:continue
    match=refs.query("fuente==@code and muestra==@label and senal==@k and respuesta=='cog' and ajuste=='principal'")
    assert np.isclose(match.p_hc3.item(),a.p.item(),atol=1.e-8)
   pool.append(results)
   print(code,label,len(Z),int((q<.05).sum()),'min q',round(q.min(),6),results.nsmallest(3,'p').GeneName.to_list(),flush=True)
 x=pd.concat(pool,ignore_index=True);x['q_global']=bh(x.p)
 save(x,'sinaptica_panel')
 print(x.query("muestra=='alta' and GeneName in @MAIN")[['fuente','GeneName','r','p','q','puesto']].round(5).to_string(index=False),flush=True)
def missing(d,z):
 # El coeficiente de SST como respuesta es lineal en todos los valores ausentes.
 t=d.assign(**z);outputs=[]
 lo,hi=np.nanmin(t.SST),np.nanmax(t.SST)
 for subset,f in blocks(t):
  for target in ['VGF','cog','pareja_cog']:
   C=conf(f,'union' if target=='VGF' else 'principal')
   H,_=proj(C)
   x=zscore(f['VGF' if target=='VGF' else 'cog'].to_numpy())
   a=H@x;w=a/(a@a);orig=f.SST.to_numpy()
   mask=~np.isfinite(orig)
   shift=f.VGF.to_numpy() if target=='pareja_cog' else np.zeros(len(f))
   scale=2 if target=='pareja_cog' else 1
   def estimate(y):
    res=(y+shift)/scale
    b=w@res;assert np.isclose(b,np.linalg.lstsq(np.c_[x,design(C)],res,rcond=None)[0][0])
    return b,pr(x,res,C)
   for key,l,h in [('mitad',*np.nanquantile(t.SST,[.25,.75])),('bajos',lo,np.nanquantile(t.SST,.25)),('observado',lo,hi),('ampliado',lo-1,hi+1)]:
    first=np.where(mask,np.where(w<0,h,l),orig)
    second=np.where(mask,np.where(w<0,l,h),orig)
    b,r=estimate(first);u,v=estimate(second)
    assert b<=u
    outputs.append([subset,target,key,len(x),mask.sum(),l,h,b,u,b<=0<=u,r,v])
 a=pd.DataFrame(outputs,columns='muestra contraste escenario n ausentes supuesto_li supuesto_ls limite_inf limite_sup incluye_cero r_extremo_i r_extremo_s'.split())
 save(a,'sinaptica_limites')
 print(a.query("escenario=='observado' and muestra!='baja'")[['muestra','contraste','ausentes','limite_inf','limite_sup']].round(4).to_string(index=False),flush=True)
def cv(d,A):
 rng=np.random.default_rng(10855);out=[]
 for sm,f in blocks(d):
  for subset in ['todos','con_SST']:
   take=np.isfinite(A['SST'][f.index,0]) if subset=='con_SST' else np.ones(len(f),bool)
   g=f[take].copy()
   Y=g.cog.to_numpy();ix=np.arange(len(Y));bt=g.lote.to_numpy()
   scores={};visits=np.zeros(len(Y))
   for tr,te in folds(bt,ix):
    visits[te]+=1
    assert not set(bt[te])&set(bt[tr])
    def med(x):return trainz(np.median(trainz(x,tr),axis=1),tr)
    X={k:med(v[g.index]) for k,v in A.items() if k not in ['SST','TAC1']}
    X['graninas']=med(np.column_stack([X[k] for k in GR4]))
    X['sinapsis']=med(np.column_stack([X[k] for k in SY6]))
    if subset=='con_SST':
     X['SST']=med(A['SST'][g.index]);X['pareja']=trainz(.5*(X['SST']+X['VGF']),tr)
    models={k:X[k] for k in ['VGF','NPTX2','NRN1','sinapsis','graninas']}
    models['VGF_mas_G']=np.c_[X['VGF'],X['graninas']]
    models['NPTX2_mas_G']=np.c_[X['NPTX2'],X['graninas']]
    if subset=='con_SST':models.update({'SST':X['SST'],'pareja':X['pareja'],'pareja_mas_G':np.c_[X['pareja'],X['graninas']]})
    clinical=g[['edad','mujer','educ','pmi','lesion']].to_numpy(float)
    baselines={'media':np.empty((len(g),0)),'clinica':clinical,'sinapsis':X['sinapsis'][:,None],'grupo':pd.get_dummies(g.grupo,dtype=float).to_numpy()}
    for base,M in baselines.items():
     for k in ['base']+list(models):
      if k==base:continue
      U=M if k=='base' else np.column_stack([M,models[k]])
      pred=fit_small(U,Y,tr,te)
      if k in ['pareja_mas_G','VGF']:
       y=Y.copy();y[te]+=90
       assert np.array_equal(pred,fit_small(U,y,tr,te))
      scores.setdefault((base,k),np.zeros(len(Y)))[te]=pred
   assert (visits==1).all()
   err=np.column_stack([rng.choice(ix[bt==u],(4999,(bt==u).sum())) for u in np.unique(bt)])
   for (base,k),pr in scores.items():
    if k=='base':continue
    bef=(Y-scores[base,'base'])**2;aft=(Y-pr)**2
    g0=np.sqrt(bef.mean());g1=np.sqrt(aft.mean());M=np.sqrt(((Y-scores['media','base'])**2).mean())
    bs=100*(1-np.sqrt(aft[err].mean(axis=1)/bef[err].mean(axis=1)))
    out.append([sm,subset,base,k,len(g),len(np.unique(bt)),M,g0,g1,100*(1-g1/M),100*(1-g1/g0),*np.quantile(bs,[.025,.975]),sum((aft[bt==u]-bef[bt==u]).sum()<0 for u in np.unique(bt))])
 T=pd.DataFrame(out,columns='grupo conjunto base modelo n lotes rmse_media rmse0 rmse mejora_media mejora li ls favorables'.split());save(T,'sinaptica_pred')
 print(T.query("grupo=='alta' and base=='media' and conjunto=='con_SST'")[['modelo','n','mejora','li','ls','favorables']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
 d,v,raw=initial()
 scanall(d,raw)
 missing(d,v['S3'])
 cv(d,raw['S3'][3])
