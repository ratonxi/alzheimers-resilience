from puente_placas import *
from scipy.special import comb
from scipy.optimize import minimize
from itertools import product
from functools import lru_cache
import gzip
@lru_cache(None)
def syn_data(n=3):
 code,d=syn_design()
 x,m=gene_syn(code,n);z=geneview(x,m)
 a=synfile(1)
 d=d.assign(canal=a.Number.astype(str).to_numpy(),lncal=x.notna().mean(axis=1))
 assert d.canal.nunique()==10
 return d,z
def chosen(z,k='base'):
 f=locked();own=subgroups(z.columns)
 G={q:(own[q]&f[q] if k=='base' else own[q]) for q in ROMA}
 return sorted(set.union(*(G[q] for q in ROMA[:-1]))),sorted(G['V'])
def score(z,A,B):
 return z[list(A)].mean(axis=1)-z[list(B)].mean(axis=1)
def details(z,A,B):
 p=set(path_mito().index)
 used=[g for g in z if g not in set(A+B) and g not in removegenes()]
 pre=[g for g in z if g in 'SYT1 SYP SNAP25 STXBP1 SYN1 SYN2'.split()]
 post=[g for g in z if g in POSTGEN]
 ot=[g for g in used if g not in p]
 mt=[g for g in used if g in p]
 ref=z[ot]
 # Intercept and slope on the samples' unlabelled non-mitochondrial mean profile.
 j=ref.mean();w=st(j)
 slope=ref.values@w/(len(w)-1)
 v0=z[A].mean().mean()-z[B].mean().mean()
 scale=slope/j.std()
 t=score(z,A,B)
 norm=z[mt].mean(axis=1)
 a=pd.DataFrame(dict(senal=t,mito=norm-ref.mean(axis=1),pre=z[pre].mean(axis=1)-ref.mean(axis=1),
   post=z[post].mean(axis=1)-ref.mean(axis=1),media=ref.mean(axis=1),disp=ref.std(axis=1),mediana=ref.median(axis=1),
   iqr=ref.quantile(.75,axis=1)-ref.quantile(.25,axis=1),pendiente=scale,
   sigma=norm*0.+v0,corregida=t-v0*(scale-1),normada=t/scale,
   sd=t/ref.std(axis=1)*ref.std(axis=1).mean(),
   rango=score(z.rank(axis=1,pct=True),A,B)))
 y=z.sub(z.mean(),axis=1)
 a['mediana_centrada']=y[A].median(axis=1)-y[B].median(axis=1)
 # Quantile normalisation within material, including every complete species.
 table=z.to_numpy();ix=table.argsort(axis=1,kind='stable')
 summary=np.take_along_axis(table,ix,axis=1).mean(axis=0)
 qual=pd.DataFrame(summary[ix.argsort(axis=1)],index=z.index,columns=z.columns)
 a['cuantiles']=score(qual,A,B)
 sel=z[ot];levels=sel.mean().sort_values()
 def fit_by_bin(n):
  slices=np.array_split(levels.index.to_numpy(),n)
  levels0=np.array([levels[q].mean() for q in slices])
  xx=np.array([sel[q].mean(axis=1).values for q in slices]).T
  out=np.zeros(len(z))
  for g,c in [(A,1.),(B,-1.)]:
   for i,u in enumerate(xx):
    pred=np.interp(z[g].mean().values,levels0,u)
    out[i]+=c*pred.mean()
  return t-out
 for n in (10,30):a['bins'+str(n)]=fit_by_bin(n)
 return a
BASE_SY=['edad','mujer','educ','pmi','lesion']
def sy_design(d,stage):
 if stage=='alta':return d[d.alta==1],BASE_SY
 if stage=='baja':return d[d.alta==0],BASE_SY
 return d,['alta']+BASE_SY
def test_sy(t,how='global',extra=None):
 d,adj=sy_design(t,how)
 return cleanfit(d,adj+(extra or []),lot=True)
def clustered(y,X,W,fg):
 # Whole-batch influence (wild signs under the constrained model) is descriptive with ten blocks.
 h=np.eye(len(X))-W@np.linalg.pinv(W)
 x=h@X;z=h@y
 vals=[x[q]@z[q] for q in fg.values()]
 tested=np.array(list(product([-1,1],repeat=len(vals))))@np.array(vals)
 p=np.mean(abs(tested)>=abs(np.sum(vals))-1.e-10)
 return dict(p_lote_sens=p,lotes_pos=int((np.array(vals)>0).sum()),lotes=len(vals))
def sy_checks():
 d,z=syn_data()
 cases=[];sensitivity=[];weight=[];allests=[]
 for mode in ['base','propia']:
  A,B=chosen(z,mode)
  print(mode,len(A),len(B),flush=True)
  m=details(z,A,B)
  dd=d.join(m)
  slot=pd.get_dummies(dd.canal,prefix='pos',dtype=float,drop_first=True)
  dd=dd.join(slot)
  for stage in ['global','alta','baja']:
   j,W,fr=test_sy(dd,stage)
   L=j.libre.to_numpy(dtype=float)
   blocks=j.groupby('lote').indices
   sub=j.groupby(['lote','alta']).indices
   rr=run_matrix(j[['senal']].to_numpy(),L,W).iloc[0]
   perm=permute(j.senal,L,W,sub,8192+len(j),B=49999)
   c0=clustered(j.senal.values,L,W,blocks)
   for typ,keys in [('lote',j.lote.unique()),('canal',j.canal.unique()),('donante',[])]:
    if typ=='donante':continue
    for ix,k in enumerate(sorted(keys)):
     t=dd[dd[typ]!=k]
     h=test_sy(t,stage)
     if h is None:continue
     f,Z,rho=h
     r=run_matrix(f[['senal']].values,f.libre.values,Z).iloc[0]
     sensitivity.append(dict(panel=mode,estrato=stage,omite=typ,unidad=ix+1,n=len(f),**routine(r,None)))
   q=run_matrix(z.loc[j.index,A+B].to_numpy(),L,W)
   for g,t in zip(A+B,['I-IV']*len(A)+['V']*len(B)):
    x,y=[i for i in A if i!=g],[i for i in B if i!=g]
    w=score(z,x,y).loc[j.index]
    r=run_matrix(w.values[:,None],L,W).iloc[0]
    sensitivity.append(dict(panel=mode,estrato=stage,omite=t,unidad=g,n=len(j),**routine(r,None)))
    weight.append(dict(panel=mode,estrato=stage,grupo=t,gen=g,n=len(j),**routine(q.iloc[(A+B).index(g)],None)))
   cases.append(dict(panel=mode,estrato=stage,n=len(j),gl=len(j)-W.shape[1]-1,**routine(rr,None),**c0,**perm))
   for name,c in [('principal',[]),('canal',list(slot)),('mito',['mito']),('cantidad',['media','disp']),('pendiente',['pendiente']),('robusto',['mediana','iqr']),('qc',['lncal']),('sinapsis',['pre','post']),('full',['pre','post','mito','media','disp','lncal'])]:
    h=test_sy(dd,stage,c)
    if h is None:continue
    f,Z,rho=h
    sig=['senal','normada','corregida','sd','cuantiles','bins10','bins30','rango','mediana_centrada']
    rows=run_matrix(f[sig].values,f.libre.values,Z)
    for i,g in enumerate(sig):
     a=dict(panel=mode,estrato=stage,modelo=name,senal=g,gl=len(f)-Z.shape[1]-1,n=len(f),frac=rho,**routine(rows.iloc[i],None))
     if g in ['rango','sd','normada']:
      for k0 in ['cambio','cambio_li','cambio_ls']:a[k0]=np.nan
     allests.append(a)
 a=pd.DataFrame(cases);v=pd.DataFrame(sensitivity);u=pd.DataFrame(allests)
 save(a,'cv_syntecnica');save(v,'cv_synomite');save(u,'cv_synnormas');save(weight,'cv_synpeso')
 print(report(a,'panel estrato n cambio r p p_perm p_lote_sens lotes_pos',5))
 print(v[v.panel.eq('base')].groupby(['estrato','omite']).cambio.agg(['min','max']).round(4).to_string())
 print(u.query("panel=='base' and estrato=='global'").pivot(index='modelo',columns='senal',values='p').round(4).to_string())
if __name__=='__main__':sy_checks()
