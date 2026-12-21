"""Separate mechanical diagonal and out-of-pair information in list scores."""
from pal74_contexto import *
MASK=np.array([[j in w for j in range(6)]for w in itertools.combinations(range(6),3)])
assert MASK.shape==(20,6)and np.all(MASK.sum(0)==10)
def calc(x,y):
 # x = list x 6 signals. y analogously, all normalized by the norm of the sums.
 A=x.sum(1);B=y.sum(1);n=np.linalg.norm(A)*np.linalg.norm(B)
 if n<1.e-10:return
 m=x.T@y/n;diag=m.trace();off=m.sum()-diag
 assert abs(m.sum()-A@B/n)<1.e-9
 nx=np.linalg.norm(x)*np.linalg.norm(y)
 rows=[]
 def add(tag,t):
  rows.append(dict(medida=tag,r=t))
 add('total',m.sum());add('misma',diag);add('resto',off)
 add('individual',np.sum(x*y)/nx)
 add('cinco',cor(x.ravel(),(B[:,None]-y).ravel()))
 self0=cor(x.ravel(),y.ravel())
 add('especificidad',self0-cor(x.ravel(),(B[:,None]-y).ravel()))
 dist=np.subtract.outer(np.arange(6),np.arange(6))
 for d in range(1,6):
  add('distancia'+str(d),m[abs(dist)==d].sum())
 for k,test in [('posterior',dist<0),('anterior',dist>0),('pares',(dist!=0)&(dist%2==0)),('impares',dist%2!=0)]:
  add(k,m[test].sum())
 a=x@MASK.T.astype(float);b=y@(~MASK).T.astype(float)
 w=np.array([cor(r,t)for r,t in zip(a.T,b.T)])
 if np.isfinite(w).all():add('mitades',w.mean())
 for tag,sel in [('primera',np.arange(6)<3),('par',np.arange(6)%2==0)]:
  add(tag+'_a_b',cor(x[:,sel].sum(1),y[:,~sel].sum(1)))
  add(tag+'_b_a',cor(x[:,~sel].sum(1),y[:,sel].sum(1)))
 return rows
def residual0(a,mode):
 if mode=='ajustado':
  design=[onehot(a[k].to_numpy())for k in ('estudio','turno','lado')]
  w,df=ortho(a[['post','pre','acierto']].to_numpy(dtype=float),design)
  x=w.reshape(-1,6,3)
 else:x=a[['post','pre','acierto']].to_numpy(dtype=float).reshape(-1,6,3)
 return x-x.mean(0)
def analyze0(t):
 n=t.groupby(['persona','orden','sesion','lista']).transform('size')
 data=t[n==6].sort_values(['persona','orden','sesion','lista','estudio'])
 res=[]
 for (who,hist),g in data.groupby(['persona','orden']):
  for mode in ('base','ajustado','larga'):
   if mode!='base'and hist!='todas':continue
   blocks=defaultdict(list)
   for sess,q in g.groupby('sesion'):
    if mode=='larga'and len(q)<60:continue
    nums=q.lista.to_numpy().reshape(-1,6)[:,0]
    assert np.all(q.estudio.to_numpy().reshape(-1,6)==np.arange(6))
    x=residual0(q,mode)
    adj=np.diff(nums)==1
    blocks['nivel'].append(x)
    if not adj.any():continue
    h=np.diff(x,axis=0)[adj]
    blocks['cambio'].append(h)
    blocks['centrado'].append(h-h.mean(0))
   for label,lis in blocks.items():
    r=np.vstack(lis)
    if len(r)<10:continue
    for idx,tag in enumerate(('post','pre')):
     s=calc(r[:,:,idx],r[:,:,2])
     if s:
      res.extend(dict(persona=who,orden=hist,control=mode,fase=tag,escala=label,n=len(r),**row)for row in s)
 return pd.DataFrame(res).dropna()
def run():
 t=analyze0(here('contexto'));local_df(t,'diagonal')
 v=here('contexto_resultados')
 for w in ('nivel','cambio'):
  a=t[(t.control=='base')&(t.orden=='todas')&(t.medida=='total')&(t.escala==w)&(t.fase=='post')].sort_values('persona')
  b=v[(v.orden=='todas')&(v.medida==w)].sort_values('persona')
  assert np.array_equal(a.persona,b.persona)and np.array_equal(a.n,b.n) and np.allclose(a.r,b.post,atol=1.e-9)
 rows=[]
 for (h,m,f,k,s),z in t.groupby(['orden','control','fase','escala','medida']):
  primary=h=='todas'and m=='base'and f=='post'and k in ('nivel','cambio')and s in ('misma','resto','mitades')
  rows.append(dict(orden=h,control=m,fase=f,escala=k,medida=s,n=z.n.sum(),principal=primary,**agg(z.r,0,primary)))
 d=pd.DataFrame(rows);z=d[d.principal].copy()
 assert len(z)==6 and z.p_inversion.notna().all()
 z['holm6']=holm(z.p_inversion.to_numpy())
 write(z,'diagonal_seis');write(d,'diagonal_anexo')
 print(z[['escala','medida','personas','n','media','li','ls','p_inversion','holm6']].round(5).to_string(index=False))
if __name__=='__main__':run()
