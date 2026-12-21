from vgf_funcion import *
import itertools
from scipy.special import stdtr
EXTRA={
 'base':[],'nr':['NRN1'],'pre':['PRE'],'vg':['VGF'],'sc':['SCG2'],'np':['NPTXR'],'vgsc':['vg_SCG2'],'vg3':['vg_G3'],'vg5':['vg_G5'],
 'doble':['VGF','SCG2'],'sinapsis':['PRE','NRN1'],'sinapsis_vg':['PRE','NRN1','VGF'],'sinapsis_sc':['PRE','NRN1','SCG2'],
 'sinapsis_vgsc':['PRE','NRN1','vg_SCG2'],'sinapsis_vg3':['PRE','NRN1','vg_G3'],'sinapsis_vg5':['PRE','NRN1','vg_G5'],
 'sinapsis_doble':['PRE','NRN1','VGF','SCG2'],'sinapsis_np':['PRE','NRN1','NPTXR'],'baja':['SCG2','NRN1'],
 'vg_pre':['vg_PRE'],'nr_pre':['R_NRN1'],'neurita':['NRN1','VGF'],'neurita_razon':['NRN1','vg_SCG2']}
COMPARA=[('base','vg'),('base','vgsc'),('base','sinapsis'),('vg','vgsc'),('vg','doble'),('sinapsis','sinapsis_vg'),('sinapsis','sinapsis_vgsc'),
 ('sinapsis','sinapsis_doble'),('sinapsis_vg','sinapsis_vgsc'),('sinapsis_vg','sinapsis_doble'),('sinapsis_vgsc','sinapsis_doble'),
 ('sinapsis','sinapsis_vg5'),('sinapsis','sinapsis_vg3'),('sinapsis','sinapsis_np'),('nr','neurita_razon')]
def setup(d,cols):
 blocks=[]
 for _,s in d.groupby('lote',sort=True):
  assert len(s)>=2 and s.libre.nunique()==2
  f=s[['libre']+cols].to_numpy(dtype=float,copy=True)
  assert np.isfinite(f).all()
  f-=f.mean(0)
  c=s.libre.eq(1).to_numpy()
  pairs=(f[c,None,1:]-f[~c,1:]).reshape(c.sum()*(~c).sum(),len(cols))
  blocks.append((f.T@f,pairs,len(s)))
 return np.stack([t[0] for t in blocks]),[t[1] for t in blocks],np.array([t[2] for t in blocks])
def fit(H):
 # solving on sums of squares in the original coordinates is identical to standardizing predictors within training and penalizing by 0.05*n.
 G=H[...,1:,1:]
 y=H[...,1:,0]
 if G.shape[-1]==0:return np.zeros_like(y)
 s=G.diagonal(axis1=-2,axis2=-1).copy()
 assert np.all(s>1.e-11)
 a=G+.05*(s[...,None,:]*np.eye(G.shape[-1]))
 return np.linalg.solve(a,y[...,None])[...,0]
def cost(W,pairs,n,beta):
 # W: [blocks,p+1,p+1], beta [reps,blocks,p]. Test-centering cancels out in every pair.
 t=np.concatenate([np.ones((*beta.shape[:2],1)),-beta],axis=-1)
 err=2*np.einsum('rki,kij,rkj->rk',t,W,t)/(n-1)[None,:]
 win=[]
 for i,pair in enumerate(pairs):
  delta=beta[:,i,:]@pair.T
  win.append(np.mean((delta>1e-12)+.5*(np.abs(delta)<=1e-12),axis=1))
 return err,np.array(win).T
def nested(d,features):
 W,pairs,n=setup(d,features)
 m=len(n);idx=np.arange(m)
 # First row leaves out the test lot only. Following rows omit an auxiliary lot from the whole procedure.
 prior=np.concatenate([np.zeros((1,m)),np.eye(m)])
 keep=1-prior
 train=(1-np.eye(m))[None,:,:]*keep[:,None,:]
 assert (train[:,idx,idx]==0).all()
 H=np.einsum('rch,hij->rcij',train,W)
 beta=fit(H)
 err,win=cost(W,pairs,n,beta)
 err_mean=(err*keep).sum(1)/keep.sum(1)
 win_mean=(win*keep).sum(1)/keep.sum(1)
 return np.sqrt(err_mean),win_mean,err[0],win[0],beta[0]
def between(train,test,features):
 W,_,_=setup(train,features)
 coef=fit(W.sum(0))
 Q,pairs,n=setup(test,features)
 err,win=cost(Q,pairs,n,np.tile(coef,(1,len(n),1)))
 return np.sqrt(err[0].mean()),win[0].mean(),len(n),win[0].tolist()
def jk(est):
 x=est[1:];m=len(x)
 se=x.std(ddof=0)*np.sqrt(m-1)
 if se<1.e-12:return dict(efecto=est[0],se=se,p=np.nan,li=est[0],ls=est[0],minimo=x.min(),maximo=x.max())
 delta=se*stats.t.ppf(.975,m-1)
 return dict(efecto=est[0],se=se,p=2*stdtr(m-1,-abs(est[0]/se)),li=est[0]-delta,ls=est[0]+delta,minimo=x.min(),maximo=x.max())
def get_frames():
 q={}
 for src,k,t,lot in small():
  if lot and k!='BA37-BA6':
   t=t.copy()
   t['R_NRN1']=t.NRN1-t.PRE
   q[k]=(t,{'simple':[],'local':dict(controls(src))['local'],'amplio':GRIDS['carga'] if src=='Johnson' else ['ab_rel','tau_cor','APP17solo','tau354']})
 return q
def go():
 rows=[];pairs=[];other=[]
 data=get_frames()
 for k,(t,zones) in data.items():
  for a,cols in zones.items():
   raw={}
   for method,more in EXTRA.items():
    use=cols+more
    raw[method]=nested(t,use)
    er,win,wx,ww,beta=raw[method]
    rows.append(dict(area=k,ajuste=a,modelo=method,n=len(t),lotes=len(wx),raiz=er[0],orden=win[0],lotes_mas=np.sum(ww>.5),
     mejora_base=100*(1-er[0]/raw['base'][0][0]),positivo=np.sum(beta[:,-1]>0) if len(use)>0 else None,
     peso_ultimo=np.mean(beta[:,-1]) if len(use)>0 else None))
   for before,after in COMPARA:
    e,w,ee,ww,_=raw[before];u,v,uu,vv,_=raw[after]
    for metric,arr,nwin in [('error',100*(1-u/e),np.sum(uu<ee-1.e-10)),('orden',100*(v-w),np.sum(vv>ww+1.e-10))]:
     pairs.append(dict(area=k,ajuste=a,inicial=before,final=after,criterio=metric,n=len(t),lotes=len(ee),lotes_mejor=nwin,**jk(arr)))
  for k0,(v,z0) in data.items():
   if k==k0 or ('BA' in k and 'BA' in k0):continue
   for mode in (['simple','local','amplio'] if k in ['banner','rosmap'] and k0 in ['banner','rosmap'] else ['simple']):
    for method,more in EXTRA.items():
     er,win,m,z=between(t,v,z0[mode]+more)
     other.append(dict(origen=k,destino=k0,ajuste=mode,modelo=method,n1=len(t),n2=len(v),lotes=m,raiz=er,orden=win,lotes_mas=np.sum(np.array(z)>.5)))
  print(k,len(rows),flush=True)
 f=pd.DataFrame(rows);z=pd.DataFrame(pairs);h=pd.DataFrame(other)
 keep=z.p.notna()
 z.loc[keep,'holm']=holm(z.loc[keep,'p'])
 p=z[(z.ajuste=='local')&z.criterio.eq('error')&(((z.inicial=='sinapsis')&(z.final=='sinapsis_vgsc'))|((z.inicial=='vg')&(z.final=='vgsc')))].copy()
 assert len(p)==8
 p['holm_ocho']=holm(p.p)
 for v,name in [(f,'lotes'),(z,'lotes_dif'),(p,'lotes_ocho'),(h,'transfiere')]:save(v,'vgf_'+name)
 print(report(p,'area inicial final lotes efecto li ls p holm_ocho lotes_mejor',4))
 print(f[f.ajuste.eq('local')].pivot(index='modelo',columns='area',values='mejora_base').round(2).to_string())
 print(h[(h.ajuste=='local')].pivot(index='modelo',columns='destino',values='orden').round(3).head(19).to_string())
def sanity():
 d=get_frames()['BA37'][0]
 fields=['APP17solo','tau354','PRE','NRN1','vg_SCG2']
 a=nested(d,fields)
 lots=sorted(d.lote.unique())
 for omit in [None,lots[2],lots[-1]]:
  err=[];ordered=[]
  for B in lots:
   if omit==B:continue
   t=d[~d.lote.isin([B,omit])]
   y=t.libre-t.groupby('lote').libre.transform('mean')
   x=t[fields]-t.groupby('lote')[fields].transform('mean')
   std=x.std(ddof=0)
   U=x/std
   coef=np.linalg.solve(U.T@U+.05*len(t)*np.eye(len(fields)),U.T@y.to_numpy())/std
   s=d[d.lote==B]
   v=(s[fields]@coef).to_numpy()
   w=s.libre.to_numpy()
   err.append(np.mean([((w[i]-w[j])-(v[i]-v[j]))**2 for i,j in itertools.combinations(range(len(w)),2)]))
   ordered.append(np.mean(v[w==1,None]>v[w==0]))
  i=0 if omit is None else lots.index(omit)+1
  assert abs(np.sqrt(np.mean(err))-a[0][i])<1e-10 and abs(np.mean(ordered)-a[1][i])<1e-10
if __name__=='__main__':sanity();go()
