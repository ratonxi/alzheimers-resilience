from multi_extraer import *
mainmet={'STG':'10xV3.1_HT','HIP':'10xMulti','MTG':'10Xv3.1','DFC':'10Xv3.1'}
kinds={'Sst':'SST','Pvalb':'PVALB','Vip':'VIP'}
outcomes=['fraccion','deteccion','SSTpm']
def describe(reg):
 src=DATA/f'multi_{reg}.parquet'
 x=mtg() if reg=='MTG' else pd.read_parquet(src)
 tab=[];qc=[]
 for name,w in x.groupby('med',observed=True):
  for typ,gen in kinds.items():
   code=CLASSES.index(typ);det=w.accepted&(w.pred==code)
   n=det.sum();k=(w.truth==code).sum();tp=(det&(w.truth==code)).sum()
   qc.append([reg,name,typ,w.id.nunique(),len(w),w.accepted.mean(),np.mean(w.truth>=0),k,n,tp,tp/max(1,n),tp/max(1,k),int((det&(w.truth<0)).sum())])
   for anchor,flag,den in [('modelo',det,w.accepted&(w.pred<18)),('atlas',w.truth==code,w.known_neuron),('acuerdo',det&(w.truth==code),w.known_neuron&w.accepted&(w.pred<18))]:
    g=w[flag].copy()
    g['u']=rare(g.n.to_numpy(),g[gen].to_numpy(),4000)
    den1=w[den].groupby('id').size()
    a=g.groupby('id').agg(nt=('id','size'),mol=(gen,'sum'),tot=('n','sum'),mediana=('n','median'),n4=('u','count'),d4=('u','sum'),mito=('mt','median'),dbl=('doub','median'),gad=('GAD1','sum'))
    assert (a.nt<=den1.loc[a.index]).all()
    a['neuronas']=den1;a['fraccion']=np.log(a.nt/a.neuronas)
    a['deteccion']=np.log((a.d4+.5)/(a.n4+1))
    a['SSTpm']=np.log(1.e6*(a.mol+.5)/(a.tot+1))
    a['GAD']=np.log((a.mol+.5)/(a.gad+.5));a['log_UMI']=np.log(a.mediana)
    a['lg_t']=np.log(P.loc[a.index,'tau_'+reg]+.01)
    a['lg_a']=np.log(P.loc[a.index,'ab_'+reg]+.01)
    a['ajuste']=anchor;a['tipo']=typ;a['region']=reg;a['method']=name
    a['main']=name==mainmet[reg]
    a['ok']=(a.n4>=15)&(a.nt>=20)
    if reg=='MTG' and typ=='Sst' and anchor=='modelo' and name=='10Xv3.1':
     f=read(R/'partes_valores_ARN.tsv');f=f[(f.tipo=='Sst')&(f.grupo=='RNA_pred')].set_index('id')
     aa=a[a.ok].loc[f.index]
     assert len(aa)==len(f)==82
     assert np.allclose(aa.deteccion,np.log(f.detection)) and np.allclose(aa.fraccion,np.log(f.f))
    tab.append(a.reset_index())
 q=pd.DataFrame(qc,columns=['region','method','tipo','personas','nuc','aceptado','conocido','ref','pred','ambas','vpp','sens','ajenas'])
 print(q[q.tipo=='Sst'].round(4).to_string(index=False),flush=True)
 f=pd.concat(tab);f.to_parquet(DATA/f'por_zona_{reg}.parquet',index=False)
 save(q,'zona_'+reg)
def pair_tests(a):
 out=[];tw=[]
 for (kind,anchor),t in a.groupby(['tipo','ajuste']):
  for u,v,ii in [('MTG','DFC','principal'),('MTG','DFC','multi'),('MTG','STG','principal'),('DFC','STG','principal'),('HIP','MTG','multi'),('HIP','DFC','multi')]:
   f=t[(t['main'] if ii=='principal' else (t.method=='10xMulti'))&t.ok]
   c=f[f.region==u].set_index('id');d=f[f.region==v].set_index('id')
   shared=c.index.intersection(d.index)
   if len(shared)<10:continue
   pars=['lg_t','lg_a','fraccion','deteccion','SSTpm','log_UMI','mito','dbl','GAD']
   diff=c.loc[shared,pars]-d.loc[shared,pars]
   for o in ['lg_t','lg_a']+outcomes:
    tw.append([kind,anchor,u,v,ii,o,len(shared),c.loc[shared,o].corr(d.loc[shared,o]),c.loc[shared,o].corr(d.loc[shared,o],method='spearman'),diff[o].std()])
   for adj,cov in [('base',[]),('amiloide',['lg_a']),('calidad',['log_UMI','mito','dbl']),('rangos',[])]:
    z=diff.rank() if adj=='rangos' else diff
    if len(z.dropna(subset=cov))<len(cov)+7:continue
    tmp=family(z.lg_t,z[outcomes],z[cov],19999 if u=='MTG' and v=='DFC' else 4999,4554)
    tmp['metodo']=ii;tmp['par']=u+'_'+v;tmp['clase']=kind;tmp['ancla']=anchor;tmp['control']=adj
    out.append(tmp)
 res=pd.concat(out);res['q_todas']=bh(res.p_perm)
 save(res,'zona_pares')
 save(pd.DataFrame(tw,columns=['tipo','ancla','r1','r2','med','variable','n','r','rho','sd_dif']),'zona_consistencia')
 pick=res[(res.clase=='Sst')&(res.ancla=='modelo')&(res.metodo=='principal')&(res.control=='base')]
 print(pick[['par','tipo','n','r','inf','sup','p_perm','q','p_max']].round(4).to_string(index=False))
 return res
def groups(a):
 out=[]
 for (kind,anchor),t in a[a['main']&a.ok].groupby(['tipo','ajuste']):
  for reg,g in t.groupby('region'):
   g=g.set_index('id')
   if len(g)<10:continue
   for adj,cov in [('base',AGE),('calidad',AGE+Q)]:
    z=family(g.lg_t.rank(pct=True),g[outcomes],P.loc[g.index,cov],9999,628)
    z['region']=reg;z['clase']=kind;z['ajuste']=anchor;z['control']=adj
    z['pct']=100*np.expm1(z.b/2);out.append(z)
 res=pd.concat(out);res['q_total']=bh(res.p_perm);save(res,'zona_regiones')
 print(res[(res.clase=='Sst')&(res.ajuste=='modelo')&(res.control=='base')][['region','tipo','n','r','pct','p_perm','q']].round(4).to_string(index=False))
def fixed(a):
 out=[]
 for (kind,anchor),t in a[a['main']&a.ok].groupby(['tipo','ajuste']):
  for label,regions in [('neocorteza',['DFC','MTG','STG']),('cuatro',['DFC','MTG','STG','HIP'])]:
   g=t[t.region.isin(regions)].copy()
   g=g[g.groupby('id').id.transform('size')>=2].reset_index(drop=True)
   if g.id.nunique()<16 or g.region.nunique()!=len(regions):continue
   for adj,cov in [('base',[]),('calidad',['log_UMI','mito','dbl']),('amiloide',['lg_a'])]:
    X=pd.concat([g[['lg_t']+cov],pd.get_dummies(g.region,drop_first=True,dtype=float),g[outcomes]],axis=1).astype(float)
    if not np.isfinite(X).all().all():continue
    ix=g.groupby('id').indices
    X=X-X.groupby(g.id).transform('mean');X=X.to_numpy()
    N=len(ix);mom=np.stack([X[v].T@X[v] for v in ix.values()])
    # Bootstrap de individuos. Una persona repetida tiene peso múltiple en sus productos cruzados centrados.
    rng=np.random.default_rng(7633)
    w=np.vstack([np.ones((1,N)),rng.multinomial(N,np.full(N,1/N),size=3999)])
    mat=(w@mom.reshape(N,-1)).reshape(len(w),*mom.shape[1:])
    a0=mat[:,:-3,:-3];rhs=mat[:,:-3,-3:]
    b=(np.linalg.pinv(a0)@rhs)[:,0,:]
    lo,hi=np.quantile(b[1:],[.025,.975],axis=0)
    # Contraste bilateral robusto por persona y gl aproximados.
    x=X[:,:-3];y=X[:,-3:]
    inv=np.linalg.pinv(x.T@x);e=y-x@inv@(x.T@y)
    infl=np.stack([inv[0]@x[v].T@e[v] for v in ix.values()])
    fac=N/(N-1)*(len(g)-N)/(len(g)-N-x.shape[1]);se=np.sqrt(fac*np.sum(infl*infl,axis=0))
    p=stats.t.sf(np.abs(b[0]/se),N-1)*2
    for j,key in enumerate(outcomes):
     out.append([label,kind,anchor,adj,key,N,len(g),int((g.groupby('id').size()==len(regions)).sum()),b[0,j],lo[j],hi[j],se[j],p[j]])
 z=pd.DataFrame(out,columns=['regiones','tipo','ancla','ajuste','variable','n','pares','completos','beta','li','ls','se','p'])
 if not len(z):return
 z['q']=z.groupby(['regiones','tipo','ancla','ajuste']).p.transform(bh);z['q_total']=bh(z.p)
 save(z,'zona_efectos_fijos')
 print(z[(z.tipo=='Sst')&(z.ancla=='modelo')&(z.ajuste=='base')].round(4).to_string(index=False))
if __name__=='__main__':
 for reg in sys.argv[1:]:
  if reg!='juntar':describe(reg)
 if 'juntar' in sys.argv:
  regs=['MTG','DFC','STG','HIP']
  t=pd.concat([pd.read_parquet(DATA/f'por_zona_{reg}.parquet') for reg in regs],ignore_index=True)
  save(t,'zona_individual');groups(t);pair_tests(t);fixed(t)
