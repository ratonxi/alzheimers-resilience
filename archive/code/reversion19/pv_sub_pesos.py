from pv_sub_celulas import *
def normalized(w):
 a=np.asarray(w,float);u=a-a.mean(axis=-1,keepdims=True)
 norm=np.linalg.norm(u,axis=-1,keepdims=True)
 assert norm.min()>1e-12
 return u/norm
def profile(idx,raw,orig):
 x=center(raw,'mediana',idx)
 e=x[:,3:].mean(1)-x[:,:3].mean(1)
 d=pd.DataFrame(e.T,index=idx,columns=['t3','t6','t12','pv'])
 for k,v in enumerate(DIFF@x[3]):d['par'+str(k)]=v
 for k,v in enumerate(OMIT@x[3]):d['omite'+str(k)]=v
 for k,v in enumerate(M@x[3]):d['perm'+str(k)]=v
 d['publicado']=idx.isin(orig.gen)
 assert np.allclose(d['pv'],d['perm0'])
 return d
def main_weights(g,add=True):
 p=normalized(g.pv);a=normalized(-g.t6)
 r=p-a*(a@p)
 q=g.publicado.to_numpy(bool)
 # El centrado dentro de la lista de 45 precede a la expansión con ceros.
 short=np.zeros(len(g));short[q]=normalized(p[q])
 w={'accion':p,'salud_6':a,'accion_ortogonal':normalized(r),'lista45':short}
 def simple(key,top,bot):
  if not set(top+bot)<=set(g.index):return
  u=np.zeros(len(g))
  u[g.index.get_indexer(top)]=1./len(top);u[g.index.get_indexer(bot)]=-1./len(bot)
  w[key]=u
 simple('GABA_ref',FAMILIAS['GABA_sintesis_envase'],BASEV)
 if add:
  for k in ['G','S','V','VGF_ref','RPH3A_pre']:
   u,v=CONTRASTES[k];simple(k,u,v)
  simple('procesa_ref',['CPE','PCSK2','SCG5','PTPRN2'],BASEV)
  simple('SLC32_GAD',['SLC32A1'],['GAD1','GAD2'])
  simple('GAD2_GAD1',['GAD2'],['GAD1'])
  simple('SST_ref',['SST'],BASEV)
  for month in [3,12]:
   a=normalized(-g['t'+str(month)])
   w['salud_'+str(month)]=a
   w['accion_orto'+str(month)]=normalized(p-a*(a@p))
  w['rango']=normalized(rankdata(p))
  lo,hi=np.quantile(p,[.01,.99])
  w['recorte']=normalized(p.clip(lo,hi))
  for col in g:
   if col.startswith(('omite','par','perm')):w[col]=normalized(g[col])
 assert np.isclose(w['accion_ortogonal']@w['salud_6'],0,atol=1e-10)
 out=pd.DataFrame(w,index=g.index);assert np.abs(out.sum(axis=0)).max()<1.e-10
 return out
def adjusted_weights(g,ref):
 rn=ref.loc[g.index]
 f=2.**rn;f=f.div(f.sum(axis=1),axis=0)
 Q=np.c_[np.ones(len(g)),f.iloc[:,:-1].to_numpy()]
 z=g[['pv','t6']].to_numpy()
 t=z-Q@np.linalg.lstsq(Q,z,rcond=1e-10)[0]
 p=normalized(t[:,0]);a=normalized(-t[:,1])
 w=pd.DataFrame(dict(accion=p,salud_6=a,accion_ortogonal=normalized(p-a*(a@p))),index=g.index)
 assert abs(w.sum(axis=0)).max()<1e-9
 return w
def weights_block(g,mode,refs):
 d=g
 if mode=='directa':return g,main_weights(g)
 if mode=='sin_APP_APOE':
  d=g[~g.index.isin(['APP','APOE'])];return d,main_weights(d,False)
 if mode=='sin_extremos':
  u=g.pv-g.pv.mean();v=g.t6-g.t6.mean()
  rank=np.argsort(np.abs((u*v).values))[::-1]
  d=g.iloc[np.sort(rank[int(np.ceil(len(g)*.01)):])]
  return d,main_weights(d,False)
 ref=refs[mode].dropna()
 d=g.loc[g.index.intersection(ref.index)]
 if len(d)<30:return None,None
 return d,adjusted_weights(d,ref)
def score_names(idx,profile,hom=None):
 if hom is None:return pd.Series(idx,index=idx).loc[idx.intersection(profile.index)]
 val=hom.loc[hom.index.intersection(profile.index)]
 return val[val.isin(idx)]
if __name__=='__main__':
 db,o,c,raw=read()
 idx,x=clean(db);g=profile(idx,x,o)
 print(g.shape,main_weights(g).columns.tolist())
