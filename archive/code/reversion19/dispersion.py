from ndu_pico import *
from scipy.stats import rankdata
Z_EX='^(?:NDU|UQCR|SDH[ABCD]$|COX[45678]|ATP5|PAFAH|GRIA|SYN[12]$|GFA[P]|STXBP1|SYT1|SMOC1|MDK|C1Q|HNRNP|SLC17|RIMS|GRM|BCKD|PDH|NRN1|NPTX|LAMP|CLU$|GRHPR|APOE|KIF|MYO5|PLD3|GALC)'
def mci_data():
 d,a,b,ann,_=inputs()
 d=d.copy();d['lpmi']=np.log(d.pmi)
 m=__import__('itg_datos').sheetitg(1);m=m[m['Analysis Performed'].str.contains('Proteomics')].copy()
 assert (m.Group.to_numpy()==d.dx.to_numpy()).all()
 d['e4']=m.iloc[:,11].astype(str).str.contains('4').astype(int).to_numpy()
 d['stroke']=pd.to_numeric(m.iloc[:,13],errors='coerce').eq(1).astype(int).to_numpy()
 d['otro']=pd.to_numeric(m.iloc[:,12],errors='coerce').eq(3).astype(int).to_numpy()
 return d,a.loc[d.alta].copy(),b.copy(),ann
def elig(t):
 return ~t.gen.str.match(Z_EX,na=False)&~t.uniprot.isin(set(wanted())|set(idsmain().values())|{'P14136','O15061','P02649','P05067','P10636','P61764','P21579','P17600','Q92777'})
def measure_profile(x,ann,pc=False):
 g=x.dropna(axis=1)
 pool=ann.index[elig(ann)&x.notna().all()]
 m=x[pool];z=pd.DataFrame(index=x.index)
 for v,k in [(x,'todo'),(g,'completo'),(m,'filtro')]:
  if v.shape[1]<16:continue
  z[k]=v.std(axis=1)
  z['rango_'+k]=v.quantile(.9,axis=1)-v.quantile(.1,axis=1)
  z['med_'+k]=v.median(axis=1)
  z['mad_'+k]=v.sub(z['med_'+k],axis=0).abs().median(axis=1)
 z['n']=x.notna().sum(axis=1)
 z['fraccion']=z.n/x.shape[1]
 if pc:
  Z=m.to_numpy();means=Z.mean(axis=0)
  u,s,v=np.linalg.svd(Z-means,full_matrices=False)
  z['pc1']=u[:,0]*s[0]*np.sign(np.corrcoef(u[:,0],z.filtro)[0,1])
  z['pc2']=u[:,1]*s[1]*np.sign(np.corrcoef(u[:,1],z.filtro)[0,1])
  z['var1']=s[0]**2/(s@s);z['var2']=s[1]**2/(s@s)
 return z,dict(n=len(x),p=x.shape[1],comunes=g.shape[1],filtro=len(pool))
def pareto(v,u):
 return (v[:,None]>u).mean()+.5*(v[:,None]==u).mean()
def separation(v,u,rng,boot=9999,perm=99999):
 v=np.asarray(v,float);u=np.asarray(u,float)
 effect=pareto(v,u);n1=len(v);n0=len(u);n=n1+n0
 h=rankdata(np.r_[v,u]);diff=n1*(n1+1)/2.
 exceed=0;z=0
 for i in range(0,perm,5000):
  mask=rng.random((min(5000,perm-i),n))
  pick=np.argpartition(mask,n1-1,axis=1)[:,:n1]
  auc=(h[pick].sum(axis=1)-diff)/(n1*n0)
  exceed+=int(np.sum(abs(auc-.5)>=abs(effect-.5)-1.e-12))
  z+=len(auc)
 a=[];b=[];M=(v[:,None]>u).astype(float)+.5*(v[:,None]==u)
 for i in range(0,boot,700):
  c=rng.integers(0,n1,(min(700,boot-i),n1));d=rng.integers(0,n0,(len(c),n0))
  a.extend(M[c[:,:,None],d[:,None,:]].mean(axis=(1,2)))
  b.extend(v[c].mean(axis=1)-u[d].mean(axis=1))
 lo,hi=np.quantile(a,[.025,.975]) if a else [np.nan,np.nan];lb,ub=np.quantile(b,[.025,.975]) if b else [np.nan,np.nan]
 overlap=(max(v.min(),u.min()),min(v.max(),u.max()))
 return dict(n1=n1,n0=n0,m1=v.mean(),m0=u.mean(),auc=effect,auc_li=lo,auc_ls=hi,b=v.mean()-u.mean(),li=lb,ls=ub,orden=int((M==1.).sum()),empate=(M==.5).sum(),
  soportev=((v>=overlap[0])&(v<=overlap[1])).sum(),soporteu=((u>=overlap[0])&(u<=overlap[1])).sum(),
  p=(exceed+1)/(z+1) if z else np.nan,superan=exceed,permutaciones=z)
def extreme_check(d,x,rng):
 # Compute the expected number of protein means outside both endpoints by permuting subjects, preserving correlation among proteins.
 v=x.dropna(axis=1).to_numpy()
 m=d.dx.eq('MCI').values;ad=d.dx.eq('AD').values;ctrl=d.dx.eq('Control').values
 assert (m|ad|ctrl).all()
 def evaluate(group):
  rest=1.-group[0]-group[1]
  def mean(w):return (w/w.sum(axis=1,keepdims=True))@v
  z=mean(group[0]);left=mean(group[1]);right=mean(rest)
  r=((z-left)*(z-right)>0).sum(axis=1)
  dev=z-(left+right)/2
  return np.stack([r,np.median(np.abs(dev),1),np.sum(np.abs(dev)>.5,axis=1)],1)
 observed=evaluate([m[None,:],ad[None,:]])[0]
 group=np.where(m,0,np.where(ad,1,2))
 simul=[];strat=[]
 for rep in range(80):
  ix=np.argsort(rng.random((250,len(d))),axis=1)
  order=group[ix]
  simul.append(evaluate([order==0,order==1]))
  sam=np.tile(group,(250,1))
  for _,u in d.groupby(['map','mujer']):
   jj=u.index.to_numpy()
   order=group[jj][np.argsort(rng.random((250,len(jj))),axis=1)]
   sam[:,jj]=order
  strat.append(evaluate([sam==0,sam==1]))
 rows=[]
 for scramble,results in [('simple',simul),('banco_sexo',strat)]:
  sim=np.vstack(results)
  for i,name in enumerate(['extremos','mediana','cambio_medio_log']):
   y=sim[:,i];rows.append(dict(escenario=scramble,tipo=name,m=v.shape[1],observado=observed[i],promedio=y.mean(),li=np.quantile(y,.025),ls=np.quantile(y,.975),maximo=y.max(),superan=(y>=observed[i]-1.e-9).sum(),p=(1+(y>=observed[i]-1.e-9).sum())/(1+len(y))))
 # Reproducibility measured by splitting donors, not proteins. Repetitions are dependent.
 halves=[]
 for rep in range(600):
  either=[]
  for key in [m,ad,ctrl]:
   ix=rng.permutation(np.flatnonzero(key));either.append(np.array_split(ix,2))
  av=np.asarray([[v[p[j]].mean(0) for p in either] for j in [0,1]])
  xx=av[:,0]-(av[:,1]+av[:,2])/2.;yy=av[:,1]-av[:,2]
  halves.append((np.corrcoef(xx)[0,1],np.corrcoef(yy)[0,1],((xx[0]*xx[1])>0).mean()))
 out=pd.DataFrame(halves,columns=['pico','AD_control','signo'])
 return pd.DataFrame(rows),out.quantile([.025,.5,.975]).reset_index()
def go():
 rng=np.random.default_rng(942300)
 d,a,b,t=mci_data();rows=[];cov=[];sens=[];corr=[]
 for name,m in [('vecina',b),('placa',a)]:
  q,cover=measure_profile(m,t,True)
  u=d.loc[m.index].join(q)
  cov.append(dict(tejido=name,**cover,pc1=q.var1.iloc[0],pc2=q.var2.iloc[0],pc_sd=q.pc1.corr(q.filtro)))
  for group,v in list(u.groupby('dx'))+[('todos',u)]:
   for s in ['todo','completo','filtro','pc1','pc2','n']:
    for r in ['edad','mujer','lpmi','map','placas','braak','cerad','mci','dem','educ','e4','filtro']:
     if v[r].nunique()<2 or s==r:continue
     corr.append(dict(tejido=name,grupo=group,medida=s,covariable=r,n=len(v[[s,r]].dropna()),r=v[s].corr(v[r]),rho=v[s].corr(v[r],method='spearman')))
  for comp in ['AD','Control'] if name=='vecina' else ['AD']:
   x=u[u.dx.isin(['MCI',comp])].copy()
   for s in q:
    if s in ['var1','var2']:continue
    core=s in ['todo','completo']
    result=separation(x.loc[x.dx=='MCI',s],x.loc[x.dx==comp,s],rng,*([9999,99999] if core else [1999,0]))
    rows.append(dict(tejido=name,referencia=comp,senal=s,principal=int(core),**result))
   for flag,mask in [('todos',x.index),('ros',x.index[x['map']==0]),('alta_b',x.index[x.braak.isin([4,5])]),('sinotra',x.index[x.otro.eq(0)]),('placa3',x.index[x.placas.ge(3)])]:
    for s in ['todo','completo','filtro','pc1']:
     for model,adj in [('minimo',CORE),('origen',CORE0),('avanzado',CORE0+['braak','cerad','stroke','e4'])]:
      fit=diag(x.loc[mask],q.loc[mask,s],'mci',[c for c in adj if x.loc[mask,c].nunique()>1])
      if fit is not None:sens.append(dict(tejido=name,referencia=comp,senal=s,muestra=flag,modelo=model,**{f:l for f,l in fit.items() if not f.startswith('cambio')}))
  print(name,cover,flush=True)
 zz=pd.DataFrame(rows);pr=zz[zz.principal==1].copy()
 assert len(pr)==6
 pr['holm']=holm(pr.p)
 for k,s in [('principal',pr),('perfil',zz),('compara',sens),('corr',corr),('datos',cov)]:save(s,'disp_'+k)
 print(report(pr,'tejido referencia senal n1 n0 m1 m0 auc auc_li auc_ls soportev soporteu p holm',6),flush=True)
 pe,ht=extreme_check(d,b,rng);save(pe,'disp_proteoma');save(ht,'disp_mitades')
 print(report(pe,None,5));print(report(ht,None,5))
if __name__=='__main__':go()
