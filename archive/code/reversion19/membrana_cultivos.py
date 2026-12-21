from membrana_49 import *
from membrana_xiong import xdata
from cota_mezcla import span,innerbounds
from scipy.special import softmax,logsumexp
from scipy.optimize import minimize
from itertools import product
TYPES=['neurona','astrocito','micro_fetal','micro_adulta','precursor_oli']
HALVES=['todos','entrenaA','entrenaB']
@lru_cache(None)
def culture0():
 v=sup(12877194,8,2)
 t=pd.DataFrame(v[1:],columns=v[0])
 u=t.Gene;sel=u.notna()&u.ne('')&~u.str.contains(r'[;|]',na=False)&~u.duplicated(keep=False)
 a=t.loc[sel].iloc[:,7:25].apply(pd.to_numeric,errors='coerce').T
 assert a.index[0]=='Neuron 1' and a.index[12]=='Microglia 1 (adult)' and a.index[-1]=='OPC 4'
 z=a.set_axis(u[sel],axis=1)
 assert z.min().min()>0
 z=z.div(z.sum(axis=1),axis=0)*1.e6
 z=z.dropna(axis=1)
 z.index=pd.MultiIndex.from_arrays([np.repeat(TYPES,[4,4,4,2,4]),[1,2,3,4]*3+[1,2]+[1,2,3,4]],names=['celula','rep'])
 return z
def mean0(x):
 return x.groupby(level='celula').mean().loc[TYPES]
@lru_cache(None)
def cultures():
 x=culture0()
 return {k:mean0(v) for k,v in zip(HALVES,[x,x[x.index.get_level_values(1)%2==1],x[x.index.get_level_values(1)%2==0]])}
@lru_cache(None)
def seq_0(den=4):
 p=np.array([q for q in product(range(den+1),repeat=len(TYPES)) if sum(q)==den])/den
 return np.vstack([p,np.ones(len(TYPES))/len(TYPES)])
def env(x):
 z=x/x.mean(axis=0,keepdims=True)
 u=np.log2(seq_0()@z)
 # Centrar por gen respecto a las mezclas de la malla.
 return ((u-u.mean(axis=0))/np.sqrt(len(u))).T
def adjust(a,b,penalty=.0002):
 # Calibración por entropía entre distribuciones de proteínas, no de personas.
 # min_u .5 ||A'u - target||² + lambda KL(u||uniforme), u no negativos y suman uno.
 y=a.mean(axis=0)
 def obj(x):
  z=b@x
  return logsumexp(z)-x@y+.5*penalty*x@x,b.T@softmax(z)-y+penalty*x
 t=minimize(obj,np.zeros(len(y)),jac=True,method='L-BFGS-B',options=dict(maxiter=660,ftol=1.e-13,gtol=5.e-9))
 u=softmax(b@t.x)
 assert np.linalg.norm(obj(t.x)[1])<2.e-5
 return u
def caps(model,panel,A,fitname,ref='uniprot'):
 p=annot().loc[A.columns]
 if ref=='uniprot':
  ga=p.trans_interna;gb=p.mat;gc=p.no_mit_tm&~p.mc;gd=p.no_mit_sol&~p.mc
 elif ref=='mc':
  ga=p.mcMIMtm;gb=p.mcMatno;gc=p.no_mit_tm&~p.mc;gd=p.no_mit_sol&~p.mc
 else:raise ValueError()
 if min(ga.sum(),gb.sum(),gc.sum(),gd.sum())<5:return None,None
 k={'modelo':model,'ajuste':fitname,'ref':ref,'numerador':ga.sum(),'denominador':gb.sum(),'externa_tm':gc.sum(),'externa_sol':gd.sum()}
 w=np.zeros(len(p))
 w[ga]=1/ga.sum();w[gb]=-1/gb.sum()
 if model=='simple':return w,k
 if model=='equilibrado':
  g=env(A.values);u=adjust(g[ga],g[gc]);v=adjust(g[gb],g[gd])
 elif model=='resta':
  u=np.ones(gc.sum())/gc.sum();v=np.ones(gd.sum())/gd.sum()
 else:raise ValueError(model)
 w[gc]=-u;w[gd]=v
 k.update(neff_tm=1/(u@u),neff_sol=1/(v@v),max_tm=u.max(),max_sol=v.max())
 assert abs(w.sum())<1.e-11 and abs(w[p.tm].sum())<1.e-10 and abs(w[p.mit|p.mc].sum())<1.e-10
 return w,k
@lru_cache(None)
def sources():
 datasets={}
 for yr,name in [(2026,'AMBOS'),(2025,'LOAD'),(2025,'EOAD'),(2025,'DS'),(2022,'AMBOS')]:
  x,y=sub(yr,name)
  datasets[str(yr)+'_'+name]=x-y
 for which,pairs in [('Human',[(128,129),(130,131)]),('Mouse',[(127,129),(128,130)])]:
  x=xdata(which)
  datasets['Xiong_'+which]=pd.DataFrame([x.loc[l]-x.loc[b] for l,b in pairs]).reset_index(drop=True)
 tab0,x=vox(2);sets=x.dropna(axis=1)
 j=tab0.radio.values
 datasets['cuadricula']=pd.DataFrame([sets.iloc[j==0].mean()-sets.iloc[j==3].mean(),sets.iloc[j<2].mean()-sets.iloc[j==3].mean()]).reset_index(drop=True)
 return datasets
def summaries(src,r):
 if src in ['Xiong_Human','Xiong_Mouse','cuadricula']:
  names={'Xiong_Human':['AD','sin_AD'],'Xiong_Mouse':['AD1','AD2'],'cuadricula':['centro','tres']}[src]
  for nm,b in zip(names,r):yield dict(contraste=nm,b=b,porc=100*np.expm1(b*np.log(2)),n=1)
 else:
  z=exact_change(r)
  yield dict(contraste='total',**z)
  if src=='2026_AMBOS':
   d=mdata(2026)[0];g=d.loc[d.alta].dx
   for nm in ['AD','MCI']:yield dict(contraste=nm,**exact_change(r[g.eq(nm).to_numpy()]))
def run():
 cu=cultures();s=culture0()
 entries=[];weights=[];bounds=[];delete=[];cross=[]
 print('Referencia',s.shape,flush=True)
 for src,mx in sources().items():
  z=mx.columns.intersection(s.columns).intersection(annot().index)
  for ref in ['uniprot','mc']:
   for meth in ['simple','resta','equilibrado']:
    for a0 in HALVES if meth=='equilibrado' else ['todos']:
     a=cu[a0].loc[:,z]
     w,cv=caps(meth,None,a,a0,ref)
     if w is None:continue
     obs=mx[z].values@w
     tags=dict(fuente=src,**cv)
     for rec in summaries(src,obs):entries.append(tags|rec)
     if ref=='uniprot' and a0=='todos':
      weights.extend([dict(fuente=src,modelo=meth,gen=g,peso=h) for g,h in zip(z,w) if h!=0])
     for k in (['todos'] if a0=='todos' else ['entrenaA','entrenaB']):
      aa=cu[k].loc[:,z].values.T
      vals=span(aa,w,eps=.0075,max_iter=2200 if ref=='uniprot' and a0=='todos' else 0)
      phy=np.log2(aa).T@w
      check=phy-phy[0]
      stats_0=dict(zip(TYPES,check))
      t0=np.log2(s[z]).to_numpy()@w
      bounds.append(tags|dict(evalua=k,n_genes=len(z),rango_rep=np.ptp(t0),**stats_0,**vals))
     if a0=='todos' and ref=='uniprot':
      for j in range(len(s)):
       q=mean0(s.drop(s.index[j]))[z].to_numpy().T
       h=np.log2(q).T@w
       # Rango interior factible, sin optimización numérica.
       tv=np.log2(seq_0()@q.T)@w
       delete.append(dict(fuente=src,modelo=meth,clase=s.index[j][0],rep=s.index[j][1],rango_puro=np.ptp(h),rango_malla=np.ptp(tv)))
  print(src,len(z),len(entries),len(bounds),flush=True)
 a=pd.DataFrame(entries);b=pd.DataFrame(bounds)
 save(a,'mem_cultivos');save(b,'mem_cotas');save(delete,'mem_cultivos_omite');save(weights,'mem_cultivos_pesos')
 print(report(b.query('ajuste=="todos" and ref=="uniprot"'),'fuente modelo numerador denominador externa_tm neff_tm neff_sol alcance cota it',4))
 print(a[(a.ref=='uniprot')&(a.ajuste=='todos')].pivot(index=['fuente','contraste'],columns='modelo',values='porc').round(3).to_string())
 return a,b
if __name__=='__main__':run()
