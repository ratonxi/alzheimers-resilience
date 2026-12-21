from base import *
PCH=OLD/'patchseq'
FEATURES=['fi_fit_slope','rheobase_i','width_rheo','input_resistance','tau','adapt_mean']
def patch():
 t=pd.read_parquet(PCH/'datos.parquet')
 ix=np.load(PCH/'nombres.npz',allow_pickle=False)
 X=np.memmap(PCH/'exp.bin',dtype='float32',mode='r',shape=(len(ix['cells']),len(ix['genes'])))
 index=pd.Index(ix['cells']);cols=pd.Index(ix['genes'])
 assert index.is_unique and cols.is_unique and t.patched_cell_container.is_unique
 i=index.get_indexer(t.patched_cell_container)
 assert i.min()>=0 and np.allclose(t.SST,X[i,cols.get_loc('SST')])
 assert np.array_equal(t.correcto.to_numpy(),np.isfinite(t[FEATURES]).all(axis=1).to_numpy())
 e=pd.read_csv(PCH/'LeeDalley_ephys_fx.csv').set_index('specimen_id')
 assert np.allclose(t[FEATURES],e.loc[t.specimen_id,FEATURES],equal_nan=True)
 for g in ['MYO5B','MYO5A','MYH10','NRN1','VGF','SYT2','RELN','TAC1','MYH9','LRP1','ADAM22']:
  if g in cols:t[g]=X[i,cols.get_loc(g)].astype(float)
 t['capa']=t.Cortical_layer.astype(str).fillna('sin')
 return t,pd.DataFrame(X[i],index=t.index,columns=cols)
def matrix0(d,mode):
 cols=['condition'];numer=['log_genes']
 if mode in ['tipo','ambos','extenso','persona']:cols+=['subtipo']
 if mode in ['capa','ambos','extenso']:cols+=['capa']
 if mode=='extenso':
  cols+=['lobe'];numer+=['Days_In_culture']
 if mode=='persona':cols+=['Donor']
 if mode=='bruto':return np.ones((len(d),1))
 c=pd.get_dummies(d[cols].astype(str),drop_first=True,dtype=float)
 M=np.c_[np.ones(len(d)),c.to_numpy(),d[numer].to_numpy()]
 return M
def residual(v,x):
 return v-x@np.linalg.pinv(x,rcond=1e-8)@v
def jack(d,x,mode,ys=FEATURES,bootstrap=False):
 u=d.dropna(subset=[x]+ys).copy()
 g,gi=np.unique(u.Donor,return_inverse=True)
 if len(g)<10:return []
 z=matrix0(u,mode);A=st(u[[x]+ys])
 w=residual(A,z);n=len(g)
 if np.linalg.norm(w[:,0])<1.e-7:return []
 def coeff(x):
  b=x[:,0]@x[:,1:]/(x[:,0]@x[:,0])
  r=b*np.linalg.norm(x[:,0])/np.linalg.norm(x[:,1:],axis=0)
  return b,r
 b,r=coeff(w);loo=[]
 for i in range(n):
  v=gi!=i
  loo.append(coeff(residual(A[v],z[v]))[0])
 loo=np.array(loo)
 se=np.std(loo,axis=0,ddof=0)*np.sqrt(n-1)
 delta=se*stats.t.ppf(.975,n-1)
 t=pd.DataFrame(dict(senal=x,ajuste=mode,medida=ys,celulas=len(u),personas=n,r=r,b=b,se=se,li=b-delta,ls=b+delta,p=2*stats.t.sf(abs(b)/se,n-1),
   omite_min=loo.min(axis=0),omite_max=loo.max(axis=0),mismo_signo=np.sum(loo*b>0,axis=0)))
 t['holm']=holm(t.p)
 if bootstrap:
  w=np.c_[z,A]
  k=z.shape[1];m=np.array([w[gi==j].T@w[gi==j] for j in range(n)])
  rng=np.random.default_rng(7633)
  weights=np.r_[np.ones((1,n)),rng.multinomial(n,[1/n]*n,4999)]
  q=(weights@m.reshape(n,-1)).reshape(len(weights),*m.shape[1:])
  cross=q[:,k:,k:]-(q[:,k:,:k]@np.linalg.pinv(q[:,:k,:k],rcond=1.e-11,hermitian=True)@q[:,:k,k:])
  beta=cross[:,0,1:]/cross[:,0,:1]
  assert np.allclose(beta[0],b,atol=1.e-6)
  t['boot_li'],t['boot_ls']=np.nanquantile(beta[1:], [.025,.975],axis=0)
 return t.to_dict(orient='records')
def analyze():
 d,m=patch();t=d[d.correcto&d.tipo.eq('SST')].copy()
 assert t.shape[0]==145 and t.Donor.nunique()==52
 n=t.groupby('subtipo')[['MYO5B','SST','SYT2']].mean()
 n['n']=t.groupby('subtipo').size();n['personas']=t.groupby('subtipo').Donor.nunique()
 n['p_positivo']=t.MYO5B.gt(0).groupby(t.subtipo).mean()
 save(n.reset_index(),'patch_tipos')
 out=[]
 for label,r in [('principal',t),('cultivo',t[t.condition=='culture']),('agudo',t[t.condition=='acute']),('original',d[d.correcto&d.subclass_label.eq('SST')]),('PVALB',d[d.correcto&d.tipo.eq('PVALB')])]:
  for mode in ['calidad','tipo','ambos','extenso','persona','bruto','capa']:
   if label=='agudo' and mode!='calidad':continue
   if label in ['original','PVALB'] and mode not in ['calidad','tipo']:continue
   for x in (['MYO5B','MYO5A','MYH10','SYT2','SST','ADAM22','MYH9','LRP1'] if label=='principal' and mode in ['calidad','tipo'] else ['MYO5B']):
    if x not in r or r[x].std()<1.e-6:continue
    values=jack(r,x,mode,bootstrap=label=='principal' and mode in ['calidad','tipo'] and x=='MYO5B')
    out.extend([dict(muestra=label,**row) for row in values])
 df=pd.DataFrame(out)
 df['q_global']=bh(df.p)
 save(df,'patch_myo')
 f=df[(df.muestra=='principal')&df.senal.eq('MYO5B')&df.ajuste.isin(['calidad','tipo'])]
 save(f,'patch_principal')
 print(report(f,'ajuste medida r p holm boot_li boot_ls'))
 print('Frec',t.MYO5B.gt(0).sum())
if __name__=='__main__':analyze()
