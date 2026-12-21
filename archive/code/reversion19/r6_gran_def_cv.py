from r6_gran_def_prot import *
from scipy.stats import rankdata
from itertools import combinations
def auc(y,x):
 if np.unique(y).size!=2:return np.nan
 x0=x[y==0];x1=x[y==1]
 s=x1[:,None]-x0
 return (np.sum(s>1.e-10)+.5*np.sum(abs(s)<=1.e-10))/s.size
def macro(y,x,lot):
 v=[auc(y[lot==u],x[lot==u])for u in np.unique(lot)]
 return np.mean(v)
def residual(Z,x):
 return x-Z@np.linalg.pinv(Z)@x
def ols(W,y,lot):
 q=W@np.linalg.pinv(W)
 pr=q@y
 raw=y-pr
 den=1.-q.diagonal()
 assert min(den)>1.e-8
 cv=y-raw/den
 e=np.zeros_like(y);e2=[]
 if len(np.unique(lot))>1:
  for tag in np.unique(lot):
   test=lot==tag
   ww=W[~test]
   b=np.linalg.lstsq(ww,y[~test],rcond=None)[0]
   e[test]=W[test]@b
   e2.append(b[-1])
 return cv,e,e2
def classif(z):
 x=contrasts(z)
 for nm,terms in [('controles',[]),('VGF',['VGF']),(CREL,[CREL]),('VGF_SCG2',['VGF_SCG2']),('VGF_SCG3',['VGF_SCG3']),('G',[BASE]),('ref',['ves']),('S',['quita_VGF']),('VGF_S',['VGF','quita_VGF']),('SCG2_3',['SCG2','SCG3']),('tres',G),('trio_fijo',['gr']),(BASE+'_mas_V',[BASE,CREL]),('VGF_ves',['VGF_ves']),('NRN1',['NRN1']),('RPH3A',['RPH3A']),('RPH3A_pre',['RPH3A_pre']),('RPH3A_mas_V',['RPH3A_pre',CREL]),('NRN1_mas_V',['NRN1',CREL]),('G_y_RPH_V',['gr_ves','RPH3A_pre',CREL])]:
  if not set(terms)<=set(x):continue
  yield nm,x[terms].to_numpy(dtype=float)
def cv(k):
 u,Z,x,y,H,cc=grams(k)
 lot=u.lote.values
 vals=[];tr=[]
 # En la validación por lote no se pueden estimar los interceptos de lotes nuevos.
 A=u[cc].values.astype(float)
 A=np.c_[np.ones(len(A)),(A-A.mean(0))/A.std(axis=0)]
 assert np.linalg.matrix_rank(A)==A.shape[1]
 unique=np.unique(lot)
 for unit,B in [('persona',Z),('lote',A)]:
  if len(unique)<2 and unit=='lote':continue
  res={};ef={}
  for name,z in classif(x):
   W=np.column_stack([B,z]);assert np.linalg.matrix_rank(W)==W.shape[1]
   if unit=='persona':
    pred,_,_=ols(W,y,np.zeros(len(y)))
    for i in [0,len(y)//2,len(y)-1]:
     train=np.arange(len(y))!=i
     b=np.linalg.lstsq(W[train],y[train],rcond=None)[0]
     assert np.isclose(W[i]@b,pred[i],atol=1.e-8)
   else:
    _,pred,co=ols(W,y,lot)
   res[name]=pred
   ef[name]=np.mean((pred-y)**2)**.5
  for name,p in res.items():
   e=np.sqrt(np.mean((p-y)**2));m=macro(y,p,lot)
   vals.append(dict(area=k,unidad=unit,modelo=name,n=len(y),lotes=len(unique),rmse=e,porc_base=100.*(1.-e/ef['controles']),porc_vgf=100.*(1.-e/ef['VGF']),auc=auc(y,p),auc_lote=m,delta_auc=m-macro(y,res['VGF'],lot),delta_vgf=auc(y,p)-auc(y,res['VGF'])))
  for name,base in [(CREL,'VGF'),(CREL,'VGF_SCG2'),(CREL,'controles'),('RPH3A_mas_V','RPH3A_pre'),('RPH3A_mas_V',CREL),('NRN1_mas_V','NRN1')]:
   if name not in res or base not in res:continue
   p=res[name];r=res[base]
   g=((r-y)**2-(p-y)**2)
   a=np.array([np.sum(g[lot==j]) for j in unique])
   tr.append(dict(area=k,unidad=unit,modelo=name,base=base,n=len(y),lotes=len(unique),personas_favor=(g>0).sum(),lotes_favor=(a>0).sum(),tot=g.sum(),omitir_peor=g.sum()-g.max(),omitir_lote_peor=g.sum()-a.max()))
 return vals,tr
def stability(k):
 u,Z,x,y,H,c=grams(k)
 lot=u.lote.values;w=contrasts(x)
 u=u.copy();u['S']=w.SCG2/2.+w.SCG3/2.
 cols=['VGF','VGF_SCG2','VGF_SCG3',CREL,'RPH3A_pre',BASE,'quita_VGF','gr','ves']
 r=[]
 for nm in ['persona','lote']:
  if nm=='lote'and k in UW:continue
  t=[];gg=lot if nm=='lote'else np.arange(len(y))
  for j in np.unique(gg):
   ix=gg!=j
   z=Z[ix]
   R=residual(z,np.column_stack([y[ix],w.loc[ix,cols]]))
   l=R[:,0]
   t.append(l@R[:,1:]/(l@l))
  t=np.stack(t)
  v=pd.DataFrame(dict(area=k,unidad=nm,senal=cols,menor=t.min(0),mayor=t.max(0),veces_pos=(t>0).sum(0),total=len(t)))
  r.append(v)
 return pd.concat(r,ignore_index=True)
def transfer():
 a=[];b=[];c=[];z={}
 for k in SITES:
  x,y=cv(k);a+=x;b+=y;c.append(stability(k))
  print(k,len(a),flush=True)
 a=pd.DataFrame(a);b=pd.DataFrame(b);c=pd.concat(c,ignore_index=True)
 save(a,'r6_gran_trio_cv');save(b,'r6_gran_trio_estabilidad');save(c,'r6_gran_trio_omitir')
 print(report(a[a.modelo.eq(CREL)],'area unidad n auc auc_lote porc_base porc_vgf delta_vgf delta_auc',4))
 print(report(c[c.senal.eq(CREL)],'area unidad menor mayor veces_pos total',4))
if __name__=='__main__':transfer()
