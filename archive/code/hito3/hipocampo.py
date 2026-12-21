from analisis import *
from scipy.spatial import cKDTree
neurona='ELAVL3 ELAVL4 NEFL NEFM NEFH MAP2 TUBB3 ENO2 UCHL1'.split()
glia='GFAP ALDH1L1 AQP4 MBP MOG PLP1 AIF1 CX3CR1'.split()
def errors(d,outcome,genes,cov):
 # La normalización de cada gen y la del panel se estiman solo con el entrenamiento.
 n=len(d);F=np.zeros((n,n));H=matrix(d,cov)
 g=d[genes].to_numpy(float)
 y=d[outcome].to_numpy(float)
 z=d[cov].to_numpy(float)
 for j in range(n):
  t=np.delete(np.arange(n),j)
  signal=std(g,t).mean(axis=1)
  x=std(np.column_stack([z,signal]),t)
  X=np.column_stack([np.ones(n),x]);C=X[t]
  penalty=np.eye(C.shape[1])*.1*len(t);penalty[0,0]=0
  F[j,t]=X[j]@np.linalg.solve(C.T@C+penalty,C.T)
 assert np.allclose(F.sum(axis=1),1) and np.allclose(F.diagonal(),0)
 return H@y,F@y
def matched(X,g,panel,d,Y,cov,r,rng):
 # 100 vecinos de abundancia y dispersión próximas por gen. No iguala correlación intrapanel.
 z=np.column_stack([X.mean(axis=0),X.std(axis=0)])
 z=std(z,np.arange(len(g)))
 pool=np.where(~np.isin(g,pre+post)&(X.std(axis=0)>1e-8))[0]
 ks=np.isin(g,panel)
 ind=pool[cKDTree(z[pool]).query(z[ks],k=100)[1]]
 n=5000
 draws=np.empty((n,len(panel)),int)
 for j,line in enumerate(ind):
  k=rng.choice(line,n)
  while (q:=(draws[:,:j]==k[:,None]).any(axis=1)).any():k[q]=rng.choice(line,q.sum())
  draws[:,j]=k
 R=std(X,np.arange(len(d)))
 scores=sum(R[:,col] for col in draws.T)/len(panel)
 rr=partial(d[Y].to_numpy(float),scores,des(d,cov))[0]
 return dict(n_azar=n,mediana=np.median(rr),q05=np.quantile(rr,.05),q95=np.quantile(rr,.95),cola=(1+(rr>=r).sum())/(n+1))
def hip():
 arr=np.load(data/'hipocampo.npz');g=arr['genes']
 cases=[];sensitivity=[];points=[];extra=[];comparison=[];random=[]
 rng=np.random.default_rng(128221)
 for f,tag,y,cov in [('k_hip','kentucky','mmse',age+['braak','nft','pmi']),('m_hip','sinai','negCDR',age+['braak','placas','ovillos','pmi','ph'])]:
  d=read(f);X=arr[tag].astype(float)
  if tag=='sinai':
   d[y]=-d.cdr
   cond=d.cdr>=1
  else:cond=d.grupo!='Control'
  panels={'vesiculas':[x for x in pre if x in g],'receptores':[x for x in post if x in g],'neurona':neurona,'glia':glia,'SYN1':['SYN1'],'GRIA2':['GRIA2']}
  for nm,genes in panels.items():
   for gene in genes:d[gene]=X[:,np.where(g==gene)[0][0]]
   if nm not in genes:d[nm]=std(d[genes].to_numpy(),np.arange(len(d))).mean(axis=1)
  comparison.append(dict(banco=tag,paneles=d.vesiculas.corr(d.receptores),pre_neurona=d.vesiculas.corr(d.neurona),post_neurona=d.receptores.corr(d.neurona),
                     pre_glia=d.vesiculas.corr(d.glia),post_glia=d.receptores.corr(d.glia)))
  for name,gg in panels.items():
   r,P=score(d,y,name,cov,tag+'_'+name)
   p0,p1=errors(d,y,gg,cov);Y=d[y].to_numpy(float)
   r.update(banco=tag,ahorro=100*(1-((Y-p1)**2).sum()/((Y-p0)**2).sum()),rmse=np.mean((Y-p1)**2)**.5,mae=np.abs(Y-p1).mean())
   P['pred0']=p0;P['pred1']=p1;P['banco']=tag;P['panel']=name;P['afectados']=cond;P['braak']=d.braak
   P['neurona']=d.neurona;P['glia']=d.glia
   points.append(P);cases.append(r)
   if name not in ['vesiculas','receptores','SYN1','GRIA2']:continue
   other='receptores' if name=='vesiculas' else 'vesiculas'
   mods=[('afectados',d[cond],cov),('braak4',d[d.braak>=4],cov),('neuronal',d,cov+['neurona']),('composicion',d,cov+['neurona','glia']),('edad_sexo',d,age),('simple',d,[])]
   if len(gg)>1:
    mods.append(('otro_panel',d,cov+[other]))
    random.append(dict(banco=tag,panel=name,r=r['r'],**matched(X,g,gg,d,y,cov,r['r'],rng)))
   for key,sel,columns in mods:
    sel=sel.copy()
    if len(gg)>1:sel[name]=std(sel[gg].to_numpy(),np.arange(len(sel))).mean(axis=1)
    sub,xx=score(sel,y,name,columns,tag+'_'+name+'_'+key)
    for k in ['ahorro','rmse0','rmse','mae','mae0','p_perm']:sub.pop(k)
    sub.update(banco=tag,condicion=key);sensitivity.append(sub)
   if len(gg)>1:
    for gene in gg:
     value,p=partial(d[y],d[gene],des(d,cov))
     extra.append(dict(banco=tag,panel=name,gen=gene,r=value,p=p))
 df=pd.DataFrame(cases)
 for subset in [['vesiculas','receptores'],['SYN1','GRIA2']]:
  use=(df.banco=='sinai')&df.predictor.isin(subset)
  df.loc[use,'holm2']=adjust(df.loc[use,'p'])
 write(df,'hipocampo');write(sensitivity,'hip_sensibilidad');write(pd.concat(points),'hip_puntos')
 write(extra,'hip_genes');write(random,'hip_azar');write(comparison,'hip_correlaciones')
 print(df[['test','n','r','lo','hi','p','holm2','rho','ahorro','min_r','max_r']].round(4).to_string(index=False))
 print(pd.DataFrame(sensitivity).query('predictor in ["vesiculas","receptores"]').pivot(index='condicion',columns=['banco','predictor'],values='r').round(3))
 print(pd.DataFrame(comparison).round(3));print(pd.DataFrame(random).round(3))
def loth():
 d=read('lothian');q=d[d.grosor_t.notna()]
 tests=[('mismos',q,'par_t',lk),('grosor',q,'grosor_t',lk),('ajuste_grosor',q,'par_t',lk+['grosor_t']),('producto',q,'columna_t',lk),('observador',d,'par_t',lk+['observadorB_t']),('observador_y_anticuerpo',d,'par_t',lk+['observadorB_t','anticuerpo_old_t']),('sin_mht11',d,'par_t',lk[1:]),('simple',d,'par_t',[])]
 rows=[]
 for key,t,v,c in tests:rows.append(score(t,'mht70',v,c,key)[0])
 print(pd.DataFrame(rows)[['test','n','r','p','ahorro']].round(3).to_string(index=False))
 write(rows,'lothian_sensibilidad')
if __name__=='__main__':hip();loth()
