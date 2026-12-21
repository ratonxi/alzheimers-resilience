from patch_perfiles import *
def covars(t,mode):
 if mode=='cruda':return np.zeros((len(t),0))
 cat=['condition']
 continuous=['log_genes']
 if mode!='calidad':cat+=['subtipo']
 if mode=='extenso':
  cat=['bloque','subtipo','lobe'];continuous+=['log_detectados','Days_In_culture']
 z=pd.concat([pd.get_dummies(t[cat],dtype='float64'),t[continuous]],axis=1).to_numpy(float)
 return z
def base_mats(t,mode):
 z=covars(t,mode)
 y=t[FEATURES+['SST']].to_numpy(float)
 if mode=='rangos':y=stats.rankdata(y,axis=0)
 x=design(z)
 g=t.Donor.to_numpy()
 if mode=='persona':
  x=pd.DataFrame(x).groupby(g).transform(lambda a:a-a.mean()).to_numpy()
  y=pd.DataFrame(y).groupby(g).transform(lambda a:a-a.mean()).to_numpy()
  keep=t.groupby('Donor').Donor.transform('size').to_numpy()>=2
  x,y,g=x[keep],y[keep],g[keep]
 _,d,v=np.linalg.svd(x,full_matrices=False)
 x=x@v[d>1.e-8].T
 if x.shape[1]:x=x/np.maximum(np.std(x,axis=0),.5)
 c,gg=np.unique(g,return_inverse=True)
 return x,y,gg,len(c)
def test(t,mode,seed=881):
 x,y,g,n=base_mats(t,mode)
 if n<12 or len(g)-x.shape[1]-(n if mode=='persona' else 0)<12:return None
 rng=np.random.default_rng(seed)
 # Reducción a productos cruzados por persona para remuestrear sin fragmentar registros.
 U=np.c_[x,y];a=x.shape[1]
 mats=np.stack([U[g==k].T@U[g==k] for k in range(n)])
 dr=np.r_[np.ones((1,n)),rng.multinomial(n,[1/n]*n,3999)]
 def score(w):
  B=(w@mats.reshape(n,-1)).reshape(len(w),*mats.shape[1:])
  yy=B[:,a:,a:];xy=B[:,:a,a:];xx=B[:,:a,:a]
  v=yy-np.swapaxes(xy,1,2)@(np.linalg.pinv(xx,hermitian=True)@xy) if a>0 else yy
  den=np.sqrt(np.maximum(np.diagonal(v,axis1=1,axis2=2)[:,:-1]*v[:,[-1],-1],1.e-14))
  return v[:,-1,:-1]/den
 r=score(dr);lo,hi=np.quantile(r[1:],[.025,.975],axis=0)
 res=y-x@(np.linalg.pinv(x)@y)
 assert np.allclose(r[0],unorm(res[:,-1])@unorm(res[:,:-1]),atol=1.e-7)
 # Puntuación bajo la nula con signo compartido por persona y por rasgo. Prueba aproximada, no intercambio de células.
 by_group=np.stack([res[g==k,-1]@res[g==k,:-1] for k in range(n)])
 weights=rng.choice([-1.,1.],size=(19999,n))
 z=unorm(by_group);original=np.abs(z.sum(axis=0));ref=np.abs(weights@z)
 p=(1+(ref>=original-1.e-11).sum(axis=0))/20000
 pm=(1+(ref.max(axis=1)[:,None]>=original-1.e-11).sum(axis=0))/20000
 p2=(1+(ref[:,:2].max(axis=1)[:,None]>=original[:2]-1.e-11).sum(axis=0))/20000
 loo=score(1-np.eye(n));small=loo.min(axis=0);big=loo.max(axis=0)
 b=res[:,-1]@res[:,:-1]/(res[:,-1]@res[:,-1])
 return pd.DataFrame({'ajuste':mode,'variable':FEATURES,'n':len(g),'donantes':n,'dim':a,'r':r[0],'inf':lo,'sup':hi,'p':p,'p_max':pm,'p2':np.r_[p2,[np.nan]*4],'q':bh(p),'min_sin':small,'max_sin':big,'beta':b})
def main():
 t,chan=readpatch()
 out=[]
 for name,w in samples(t):
  spec=['cruda','calidad','subtipo','rangos','persona','extenso']
  if name=='todas':spec=spec[:3]
  if name in ['PVALB','VIP','excluirChodl']:spec=spec[:3]
  if name=='agudo':spec=spec[:2]
  for mode in spec:
   u=test(w,mode)
   if u is None:continue
   u['grupo']=name;out.append(u)
   if mode=='subtipo':print(name,len(w),np.round(u.r,3).to_list(),flush=True)
 f=pd.concat(out);f['q_total']=bh(f.p);save(f,'patch_electrica')
 v=f[(f.grupo=='revisada')&f.ajuste.isin(['cruda','subtipo','rangos','persona'])]
 print(v[['ajuste','variable','donantes','r','inf','sup','p','q','p2','p_max']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':main()
