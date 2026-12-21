from noct_marco import *
from scipy import stats
def fitgroup(t,y,u,coef=0.):
 m=t.mean(0)
 s=t.std(0)
 assert (s>1.e-12).all()
 w=(t-m)/s
 b=np.linalg.solve(w.T@w+np.eye(t.shape[1])*coef,w.T@(y-y.mean()))
 return y.mean()+((u-m)/s)@b
def predict(d,fields,y,lots,alpha=0):
 u=np.zeros(len(y));h=np.zeros(len(y))
 for m in set(lots):
  s=lots==m
  t=d[fields].to_numpy(float)
  a=t[~s];b=t[s]
  u[s]=fitgroup(a,y[~s],b,alpha)
  h[s]+=1
 assert np.all(h==1)
 return u
def exact(z):
 a=np.array(list(itertools.product([-1,1],repeat=len(z))))@z
 return np.mean(np.abs(a)>=abs(np.sum(z))-1e-10)
def evaluate(d,models,deltas,y0='cog',mode='base',alpha=0):
 d=d.reset_index(drop=True)
 y=d[y0].to_numpy(float);lots=d.lote.to_numpy()
 assert np.isfinite(y).all()
 rows=[];pr={};compar=[];detail=[]
 def mse(a):return np.mean(a*a)
 for nm,cc in models.items():
  t=predict(d,cc,y,lots,alpha)
  if nm=='base':ref=t
  pr[nm]=t
  rows.append(dict(modo=mode,alpha=alpha,respuesta=y0,modelo=nm,k=len(cc),n=len(d),lotes=len(set(lots)),mse=mse(t-y),
   rmse=np.sqrt(mse(t-y)),r=np.corrcoef(y,t)[0,1],R2=1.-mse(t-y)/np.var(y),fraccion=1.-mse(t-y)/mse(ref-y),
   mae=np.mean(abs(t-y)),controles=','.join(cc)))
  if mode=='base' and y0=='cog' and alpha==0:
   for j,dx in enumerate(sorted(set(d.dx))):
    i=d.dx==dx
    detail.append(dict(modo=mode,respuesta=y0,modelo=nm,subgrupo=dx,n=int(i.sum()),mse=mse(t[i]-y[i]),sesgo=np.mean(t[i]-y[i]),
             r=np.corrcoef(t[i],y[i])[0,1]))
 for i,j in deltas:
  if i not in pr or j not in pr:continue
  loss=(pr[i]-y)**2-(pr[j]-y)**2
  split=np.array([loss[lots==k].sum() for k in sorted(set(lots))])
  jack=np.array([loss[lots!=k].mean() for k in sorted(set(lots))])
  f=dict(modo=mode,alpha=alpha,respuesta=y0,modelo0=i,modelo1=j,n=len(d),gana=int(np.sum(loss>0)),dif_mse=loss.mean(),
    gana_pct=100*loss.mean()/mse(pr[i]-y),gana_lotes=int((split>0).sum()),p_signo=exact(split),
    omite_min=jack.min(),omite_max=jack.max())
  compar.append(f)
 return rows,compar,detail
def run():
 d,z,info=data('P2');d=d.copy()
 p=P2_C
 assert d.cog.notna().all()
 deltas=[('base','fondo'),('base','cociente'),('base','resp'),('base','ambos'),('fondo','N'),('fondo','M'),('fondo','dos'),
  ('M','dos'),('N','dos'),('M','cociente'),('N','cociente'),('cociente','ambos'),('relM','cociente'),('relN','cociente'),
  ('fondo','rel2'),('relM','rel2'),('cociente','rel2'),('resp','resp_ratio'),('resp','resp_relM'),('resp_relM','resp_ambos'),
  ('lineas','lineas_ratio'),('lineas','lineas_relM'),('lineas_relM','lineas_ambos')]
 old=['resp','CI','granin','bca','prop_NRN1']
 zz=['ref_'+j for j in ['Astro','Micro','Neuro','Vaso','Oligo','Pre','Post']]
 sections=[];compare=[];sub=[]
 w=pd.get_dummies(d.dx,drop_first=True,dtype=float,prefix='dx')
 d=d.join(w)
 for mode,f,cc in [('base',d,p),('dentro',d,BASE_SY+list(w)),('composicion',d,p+zz),('otras',d.dropna(subset=['lewy','tdp','micro','macro']),p+['lewy','tdp','micro','macro']),
   ('alta',d[d.alta==1],BASE_SY),('baja',d[d.alta==0],BASE_SY)]:
  aug=dict(base=[],fondo=[BG],N=[BG,N],M=[BG,M],dos=[BG,N,M],cociente=[NM],ambos=[N,M],relN=['aN'],relM=['aM'],rel2=['aN','aM'],
     resp=['resp'],resp_ratio=['resp',NM],resp_relM=['resp','aM'],resp_ambos=['resp','aN','aM'],lineas=old,lineas_ratio=old+[NM],
     lineas_relM=old+['aM'],lineas_ambos=old+['aN','aM'])
  models={k:cc+v for k,v in aug.items()}
  for alpha in [0.,10.,30.]:
   r,c,s=evaluate(f,models,deltas,mode=mode,alpha=alpha)
   sections.extend(r);compare.extend(c);sub.extend(s)
 save(sections,'noct_predice')
 save(compare,'noct_predice_compara')
 save(sub,'noct_predice_grupos')
 a=pd.DataFrame(compare)
 print(report(a.query("alpha==0 and modo=='base'"),'modelo0 modelo1 gana_pct gana_lotes p_signo omite_min omite_max',4))
if __name__=='__main__':run()
