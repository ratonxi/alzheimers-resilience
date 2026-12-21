from pv_sub_especifico import *
from pv_sub_juntas import observations
from puente_fraccion import syn_design,gene_syn,geneview
from scipy.optimize import least_squares
from scipy.special import softmax
V1='ATP6V1A ATP6V1B2 ATP6V1C1 ATP6V1D ATP6V1E1 ATP6V1F ATP6V1G2 ATP6V1H'.split()
V0='ATP6V0A1 ATP6V0D1'.split()
V1D=['ATP6V1D'];V1A=['ATP6V1A']
PYRO=['CTSD','TPP1']
LY=['LAMP1','LAMP2']
GRUPOS={'V1':V1,'V0':V0,'V1A':V1A,'V1D':V1D,'enz2':PYRO,'enz':HYD,'LAMP':LY,'PRE':BASEV,'TWO':['SYP','SYT1'],'GABA':FAMILIAS['GABA_sintesis_envase'],'graninas':GR,'HOPS':HOPS}
PAIRS=[('V1D','V1'),('V1A','V1'),('V1D','V1A'),('V1','V0'),('V1','PRE'),('V0','PRE'),('V1D','PRE'),('V1A','PRE'),('V1','enz2'),('V0','enz2'),('V1','LAMP'),('V0','LAMP'),('V1D','enz2'),('V1D','LAMP'),('V1','enz'),('V1','TWO'),('V1D','TWO'),('TWO','enz2'),('PRE','enz2'),('GABA','V1'),('GABA','PRE'),('graninas','V1'),('graninas','PRE'),('V1','HOPS'),('LAMP','enz2')]
PRIORITY=['V1D_V1','V1A_V1','V1D_V1A','V1_V0','V1_PRE','V0_PRE','V1D_PRE','V1A_PRE','V1_enz2','V0_enz2']
def wt(g,omit=False,allgenes=False):
 g=pd.Index(g)
 out={};cov=[]
 def add(name,a,b,s=2,r=2):
  u=[k for k in a if k in g]
  v=[k for k in b if k in g and k not in u]
  if len(u)<s or len(v)<r:return
  q=np.zeros(len(g));q[g.get_indexer(u)]+=1./len(u);q[g.get_indexer(v)]-=1./len(v)
  out[name]=q
  cov.append(dict(perfil=name,n1=len(u),n0=len(v),lista1=' '.join(u),lista0=' '.join(v)if len(v)<50 else 'resto'))
 for name,gg in PAIRS:
  a,b=GRUPOS[name],GRUPOS[gg]
  add(name+'_'+gg,a,b,min(2,len(a)),min(2,len(b)))
 if allgenes:
  for key,bag in GRUPOS.items():add(key,bag,g,min(len(bag),2),10)
  for key in V1+V0+HYD+BASEV+LY+GR+['CPE','SLC32A1','GAD1','GAD2']:
   add(key,[key],g,1,10)
 if omit:
  for bag in ['enz2','enz','LAMP','PRE']:
   for tag,group in [('V1',V1),('V0',V0)]:
    second=GRUPOS[bag]
    for k in list(g.intersection(group+second)):add(tag+'_'+bag+'_sin_'+k,[t for t in group if t!=k],[t for t in second if t!=k],1 if k in group else 2,1 if k in second else 2)
 t=pd.DataFrame(out,index=g)
 assert t.shape[1]>0 and np.abs(t.sum(axis=0)).max()<1.e-9
 return t,pd.DataFrame(cov)
def axes_uv():
 # Coincidencia de nombre en humano y homología unívoca para ratón.
 human=homology()
 db,_=lcm()
 parts=[]
 for call,X,d,n,allset in observations(db):
  if call['prueba']!='P_D':continue
  name=call['clase']
  y=X.iloc[:n].reset_index(drop=True)-X.iloc[n:].reset_index(drop=True)
  if name=='Neuron':
   parts.append(y)
   continue
  z=score_names(y.dropna(axis=1).columns,pd.DataFrame(index=y.columns),human)
  yield name,'raton',y[z.index].set_axis(z.values,axis=1)
 X=pd.concat(parts,ignore_index=True);assert len(X)==17
 z=human.loc[human.index.intersection(X.dropna(axis=1).columns)]
 yield 'Neuron','raton',X[z.index].set_axis(z.values,axis=1)
 for yr in YEARS:
  d,A,B=plprep(yr,'placas')
  yield str(yr),'humano',A-B
def do_sites():
 s=[];u=[];rep=[]
 for key,org,D in axes_uv():
  assert D.columns.is_unique
  W,c=wt(D.columns,True,True)
  u.append(c.assign(serie=key))
  v=D@W
  for k,y in v.items():
   a=perc(paired(y))
   if org=='raton':
    sg=signs(len(y))
    pp=sg@y.to_numpy()
    a['p_perm']=np.mean(abs(pp)>=abs(pp[0])-1.e-10)
   s.append(dict(serie=key,especie=org,perfil=k,**a))
  if org=='raton':continue
  d,A,B=plprep(int(key),'placas')
  for mode in ['cuantil','rango','resta_abundancia']:
   t=labels(d,pd.concat([A,B],ignore_index=True),mode)@W
   delta=t.iloc[:len(A)].reset_index(drop=True)-t.iloc[len(A):].reset_index(drop=True)
   for label,x in delta.items():
    if '_sin_'in label:continue
    a=paired(x)
    if mode!='rango':a=perc(a)
    rep.append(dict(serie=key,escala=mode,perfil=label,**a))
 out=pd.DataFrame(s);out['prob']=out.p_perm.fillna(out.p)
 out['holm_todo']=holm(out.prob)
 for org in ['humano','raton']:
  m=out.perfil.isin(PRIORITY)&(out.especie==org)
  out.loc[m,'holm30']=holm(np.r_[out.loc[m,'prob'],np.ones(30-m.sum())])[:m.sum()]
 rr=pd.DataFrame(rep);rr['holm_todo']=holm(rr.p)
 for name,t in dict(sitio=out,composicion=pd.concat(u,ignore_index=True),escala=rr).items():save(t,'bomba_'+name)
 print(out[out.perfil.isin(PRIORITY+['V1_TWO','PRE_enz2'])].pivot(index='perfil',columns='serie',values='cambio_b').round(3).to_string(),flush=True)
def do_clinic():
 u=[];cover=[]
 for k,var,people,Z,X,y,conf in studies():
  direct=(var in ('cel_sin','basico'))
  W,c=wt(X.columns,False,True)
  cover.append(c.assign(serie=k,ajuste=var))
  S=X@W
  v=regress_many(S,y,Z)
  assert v is not None
  v['principal']=direct
  u.append(v.assign(serie=k,ajuste=var))
 a=pd.concat(u,ignore_index=True)
 v=a.principal&a.perfil.isin(PRIORITY)
 a.loc[v,'holm50']=holm(np.r_[a.loc[v,'p'],np.ones(50-v.sum())])[:v.sum()]
 a['holm_todo']=holm(a.p)
 for col in ['b','li','ls']:a['cambio_'+col]=100*np.expm1(a[col]*np.log(2.))
 for name,t in dict(cognicion=a,cobertura=pd.concat(cover,ignore_index=True)).items():save(t,'bomba_'+name)
 print(a[a.principal&a.perfil.isin(PRIORITY+['ATP6V1D','ATP6V1A'])].pivot(index='perfil',columns='serie',values='r').round(3).to_string(),flush=True)
 print(a[v].nsmallest(3,'p')[['serie','perfil','p','holm50','cambio_b']].round(5).to_string(index=False),flush=True)
def model(P,truth,sens='lineal'):
 # P es genes por tipos. El último tipo es la referencia de ambos estados.
 k=P.shape[1];m=len(P);a=truth
 b=np.log(2.)
 def trans(z):
  p0=softmax(np.r_[z[:k-1],0.])
  p1=softmax(np.r_[z[k-1:-1],0.])
  return p0,p1,z[-1]
 def f(z,mat):
  p0,p1,fondo=trans(z)
  return fondo+np.log2(mat@p1)-np.log2(mat@p0)
 def jac(z):
  p0,p1,fondo=trans(z)
  def one(p):
   q=(P*p[None,:])/(P@p)[:,None]
   return ((q-p[None,:])/b)[:,:-1]
  return np.c_[-one(p0),one(p1),np.ones(m)]
 if sens=='lineal':
  Q=np.c_[np.ones(m),P[:,:-1]]
  res=np.linalg.lstsq(Q,truth,rcond=None)[0]
  return lambda x:res[0]+x[:,:-1]@res[1:],True,False
 z=np.zeros(2*k-1)
 result=least_squares(lambda r:f(r,P)-a,z,jac=jac,bounds=(-5.,5.),max_nfev=900,ftol=1.e-9,xtol=1.e-9,gtol=1.e-9)
 if not result.success:
  result=least_squares(lambda r:f(r,P)-a,result.x,jac=jac,bounds=(-5.,5.),max_nfev=2000,ftol=1.e-8,xtol=1.e-8,gtol=1.e-8)
 return lambda x:f(result.x,x),result.success,np.any(abs(result.x)>=4.99)
def transport():
 db,q,s=bases(C)
 h=homology()
 ans=[];qs=[];cov=[]
 exclusion=set(sum(GRUPOS.values(),[])+Q4+['APP','APOE','MAPT','GFAP','CPE','CHGA','CHGB'])
 x=location();exclusion|=set(x.index[x.elegida])
 for tag,u in s.items():
  g=u.dropna();names=h.loc[h.index.intersection(g.index)]
  raw=2.**g.loc[names.index].set_axis(names.values,axis=0)
  p=raw.div(raw.sum(axis=1),axis=0)
  for yy in YEARS:
   d,A,B=plprep(yy,'placas')
   ix=p.index.intersection(A.columns)
   Z=(A[ix]-B[ix]).to_numpy(float)
   P=p.loc[ix].to_numpy(float)
   W,c=wt(ix)
   cov.append(c.assign(referencia=tag,serie=yy))
   test=ix.isin(exclusion)
   assert np.sum(np.any(W.to_numpy()[~test]!=0,axis=1))==0
   # Congelar la quinta parte del resto por el código, evitando ajuste en estas proteínas.
   ext=np.array([int(hashlib.sha256(o.encode()).hexdigest()[:8],16)%5==0 for o in ix])&~test
   learn=~(test|ext)
   assert sum(learn)>110 and sum(ext)>40
   for mode in ['lineal','positiva']:
    vals=[];status=[];bound=[]
    for row in Z:
     f,ok,b=model(P[learn],row[learn],mode)
     vals.append(f(P));status.append(ok);bound.append(b)
    pred=np.stack(vals)
    fit=Z[:,ext]-pred[:,ext]
    const=Z[:,ext]-Z[:,learn].mean(axis=1,keepdims=True)
    rmse=np.linalg.norm(fit,axis=1);rmse0=np.linalg.norm(const,axis=1)
    imp=100*(1.-rmse/rmse0)
    qs.append(dict(referencia=tag,serie=yy,forma=mode,n=len(Z),train=sum(learn),validacion=sum(ext),fuera=sum(test),logros=sum(status),borde=sum(bound),mejora_global=100*(1.-np.linalg.norm(fit)/np.linalg.norm(const)),mediana=np.median(imp),gana=int(sum(imp>0)),inferior=min(imp),superior=max(imp)))
    before=Z@W.to_numpy();explain=pred@W.to_numpy();after=before-explain
    for j,key in enumerate(W):
     val=perc(paired(after[:,j]))
     ans.append(dict(referencia=tag,serie=yy,forma=mode,perfil=key,base=before[:,j].mean(),predicho=explain[:,j].mean(),pct_base=100*np.expm1(before[:,j].mean()*np.log(2)),pct_predicho=100*np.expm1(explain[:,j].mean()*np.log(2)),**val))
  print(tag,flush=True)
 t=pd.DataFrame(ans);t['holm']=holm(t.p)
 for lab,v in dict(mezcla=t,modelo=pd.DataFrame(qs),componentes=pd.concat(cov,ignore_index=True)).items():save(v,'bomba_'+lab)
 print(t[t.perfil.isin(['V1_enz2','V1_PRE','V1D_V1','V1D_PRE']) & t.forma.eq('positiva')][['referencia','serie','perfil','pct_base','pct_predicho','cambio_b','p','holm']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':do_sites();do_clinic();transport()
