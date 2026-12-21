"""Do pairwise associations predict other days? Per-animal scores only. Correlation is not connectivity."""
from c74_mascara import *
from c74_traza import trace_groups
from c74_espacio import states
from c74_pruebas import fit,holm,contrast
from scipy import linalg
def pooled(z,seconds):
 b=int(4*seconds);assert b==4*seconds and 2640%b==0
 def avg(x):return x.reshape((-1,b)+x.shape[1:]).mean(1)
 a=z['n'].reshape(-1,b,z['n'].shape[1]).sum(1).astype(float)
 T=len(a)
 v=avg(z['speed']);p=avg(z['zone']);r=avg(z['r'])
 s=np.eye(6)[2*np.digitize(v,[2,5])+(r>=.8)]
 period=np.eye(22)[np.arange(T)*22//T]
 features=np.column_stack([period,p,s,np.log1p(v),np.sqrt(np.maximum(v,0)),r,r*r])
 return a,features
def normalization(a):
 l=np.sqrt(np.sum(a*a,axis=0))
 return a/np.maximum(l,1.e-10)[None,:],l>1.e-8
def project(y,x):
 q,s,v=linalg.svd(x,full_matrices=False,lapack_driver='gesvd')
 b=q[:,s>s[0]*1.e-9]
 return y-b@(b.T@y)
def matrix(y,x):
 a,z=normalization(y)
 c=a.T@a
 c[~z,:]=np.nan;c[:,~z]=np.nan
 np.fill_diagonal(c,0.)
 return c
def centered(c):
 n=len(c);assert n>=4 and np.isfinite(c).all()and np.allclose(np.diag(c),0)
 z=c.sum(axis=1)
 p=(z-z.sum()/(2*(n-1)))/(n-2)
 h=c-p[:,None]-p[None,:]
 np.fill_diagonal(h,0.)
 assert np.max(np.abs(h.sum(axis=1)))<1.e-7
 return h
def normed(X):
 x=X-X.mean(axis=1,keepdims=True)
 u=np.linalg.norm(x,axis=1,keepdims=True)
 return x/np.maximum(u,1.e-12)
def result(z):
 # Rows are days, columns are pairs; remove a pair if any day is undefined.
 ok=np.isfinite(z).all(axis=0)
 data=z[:,ok]
 if data.shape[1]<6:return dict(pares=data.shape[1])
 a=normed(data);b=a@a.T
 assert np.max(np.abs(np.diag(b)-1))<1.e-6
 return dict(pares=data.shape[1],r12=b[0,1],r13=b[0,2],r23=b[1,2],d2313=b[1,2]-b[0,2],d2312=b[1,2]-b[0,1])
def distance_bins(a,n=20):
 # Fixed quantile groups of centroid separation, irrespective of activity.
 return np.minimum(n-1,np.argsort(np.argsort(a,kind='stable'),kind='stable')*n//len(a))
def remove_group(a,s):
 v=np.bincount(s,weights=a)
 d=np.maximum(1,np.bincount(s))
 return a-(v/d)[s]
def dist_adjust(z,dist,clip=False):
 ids=distance_bins(dist,min(20,max(2,len(dist)//20)))
 a=z.copy()
 if clip:
  a=np.clip(z,np.quantile(z,.01,axis=1,keepdims=True),np.quantile(z,.99,axis=1,keepdims=True))
 return np.stack([remove_group(y,ids)for y in a])
def measures(st,d,tot):
 a=np.flatnonzero(st)
 x,y=np.triu_indices(len(a),k=1)
 i,j=a[x],a[y]
 f=d['distance'][i,j];v=d['cosine'][i,j]
 near,med,far=np.quantile(f,[1/3,.5,2/3])
 return dict(ids=a,x=x,y=y,i=i,j=j,dist=f,times=np.sqrt(tot[i]*tot[j]),sels={
 'todos':np.ones_like(v,bool),'sin_solapar':v==0,'solape':v>0,'tercio1':f<near,'tercio2':(near<=f)&(f<far),
 'tercio3':f>=far,'lejanos':(v==0)&(f>=med)})
def raw_matrices(q,sec,kind='eventos'):
 out={k:[]for k in ['cruda','bloques','conducta','completa']}
 for z in q:
  a,v=pooled(z,sec)
  if kind=='binaria':a=(a>0).astype(float)
  if kind=='traza':
   b=int(4*sec)
   a=z['trace'].astype(float).reshape(-1,b,a.shape[1]).mean(1)
  r=a-a.mean(0)
  out['cruda'].append(matrix(r,None))
  w=project(a,v[:,:22]);out['bloques'].append(matrix(w,None))
  w=project(a,v);out['conducta'].append(matrix(w,None))
  z0=normalization(w)[0] if kind=='traza'else w
  h=z0.sum(1,keepdims=True)
  c=project(z0,h)
  out['completa'].append(matrix(c,None))
 return {k:np.stack(x)for k,x in out.items()}
def adjust(M,h,transform):
 # Work with just the eligible units and use their off-diagonal means.
 x,y=h['x'],h['y'];a=h['ids']
 u=M[:,a][:,:,a]
 if transform=='tal_cual':return u[:,x,y]
 z=np.stack([centered(v)[x,y]for v in u])
 if transform=='por_celula':return z
 p=dist_adjust(z,h['dist'],transform=='recorte')
 if transform=='frecuencia':
  p=np.stack([remove_group(t,distance_bins(h['times'][:,j]))for j,t in enumerate(p)])
 return p
def run():
 rr=[];ret=[];o=[]
 for meta,g,q,ix in trace_groups():
  y=number(g)[g[0]['accepted']];s=states(y);d=opt_read(g,ix[0])
  hh={k:measures(s[k],d,y)for k in ('tres','tres15')if sum(s[k])>=5}
  for label,h in hh.items():
   o.append(dict(**meta,seleccion=label,n=len(h['ids']),pares=len(h['x']),lejanos=sum(h['sels']['lejanos']),solapan=sum(h['sels']['solape']),mediana=np.median(h['dist'])))
  for sec,kind in [(1,'eventos'),(.5,'eventos'),(2,'eventos'),(1,'binaria'),(1,'traza')]:
   mats=raw_matrices(q,sec,kind)
   for method,M in mats.items():
    if sec!=1 or kind!='eventos':
     if method not in ('cruda','completa'):continue
    active=(np.isfinite(M).sum(axis=2)>1).all(axis=0)
    for label,h in hh.items():
     if not active[h['ids']].all():
      valid=s[label]&active
      if sum(valid)<5:continue
      h=measures(valid,d,y)
     transforms=['tal_cual']
     if method=='completa':
      transforms+=['por_celula','distancia','recorte','frecuencia']if sec==1 and kind=='eventos'else ['distancia']
     for code0 in transforms:
      v=adjust(M,h,code0)
      for name,keep in h['sels'].items():
       if name not in ('todos','lejanos','sin_solapar')and not(sec==1 and kind=='eventos'and method in ('completa','cruda')):continue
       r=result(v[:,keep])
       if r['pares']<6:continue
       rr.append(dict(**meta,seg=sec,senal=kind,ajuste=method,transform=code0,seleccion=label,distancia=name,n=len(h['ids']),**r))
    if kind=='eventos'and sec==1 and method in ('cruda','completa'):
     eligible=np.where(s['tres'])[0]
     r=[]
     for j in np.flatnonzero(s['cero']):
      k=eligible[(d['cosine'][j,eligible]==0)&active[eligible]]
      x=M[0,j,k];z=M[2,j,k]
      if len(k)<8 or not np.isfinite(x+z).all()or min(np.std(x),np.std(z))<1.e-10:continue
      r.append(np.corrcoef(x,z)[0,1])
     if r:ret.append(dict(**meta,ajuste=method,n=len(r),positivos_cel=sum(a>0 for a in r),r13=np.mean(r),mediana=np.median(r)))
  print(meta['animal']+1,flush=True)
 a,b,c=map(pd.DataFrame,(rr,ret,o))
 for x,k in [(a,'pares'),(b,'pares_101'),(c,'pares_n')]:private(x,k)
 summary(a,b,c)
def summary(a,b,c):
 z=[];t=[];s=[]
 for key,y in c.groupby('seleccion'):
  z.append(dict(seleccion=key,ratones=len(y),n=y.n.sum(),pares=y.pares.sum(),lejanos=y.lejanos.sum(),solapan=y.solapan.sum(),
           mediana_min=y.mediana.min(),mediana_max=y.mediana.max()))
 out(z,'pares_n')
 for name,y in b.groupby('ajuste'):
  t.append(dict(ajuste=name,n=y.n.sum(),positivos_cel=y.positivos_cel.sum(),**fit(y.r13)))
 w=pd.DataFrame(t)
 if len(w):w['holm']=holm(w.p_signos);out(w,'pares_101');print(w.round(5).to_string(index=False),flush=True)
 cols=['seg','senal','ajuste','transform','seleccion','distancia']
 for iv,h in a.groupby(cols):
  keys=dict(zip(cols,iv,strict=True))
  assert len(h)==h.animal.nunique()
  main=keys['senal']=='eventos' and keys['seg']==1 and keys['seleccion']=='tres' and (
      iv[2:4]==('completa','distancia')and keys['distancia']in ('todos','lejanos') or
      iv[2:4]==('cruda','tal_cual')and keys['distancia']=='todos')
  for name in ['r12','r13','r23','d2313','d2312']:
   s.append(dict(**keys,medida=name,n=h.n.sum(),pares=h.pares.sum(),**fit(h[name],main)))
 a=pd.DataFrame(s);v=a.p_signos.notna()
 a.loc[v,'holm']=holm(a.loc[v,'p_signos'])
 out(a,'pares_resultado')
 print(a[v][['ajuste','distancia','medida','pares','n_animales','media','li','ls','positivos','p_signos','holm']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':run()
