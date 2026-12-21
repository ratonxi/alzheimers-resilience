"""Independent readout of non-directly-stimulated groups. Adaptive tests are reported separately."""
from r74_coincidencia_lectura import inputs,gather,design,Path,np,pd,sys,stats0,eval0,exact,tags,save,query,keys,currents
NAMES=('spikes','Vd','Vs','ga','s_na')
ZONES=('presentacion16','reserva8','lectura11')
IDEAL=np.broadcast_to([1.,-1.],(64,2,2,2))
def read(folder,seed):
 files=[folder/'senal'/f'senal_{seed}_{j}.npz' for j in tags(seed)]
 if not all(p.is_file() for p in files):return
 cells,paths=design(seed)
 v=np.empty((64,4,3,4,5,1294),dtype=np.float32)
 prev=np.empty((64,4,400),bool);now=prev.copy()
 comparisons=0
 for j,f in enumerate(files):
  a=(j%2)*32;ix=slice(a,a+32)
  with np.load(f,allow_pickle=False) as t:
   assert np.array_equal(t['semillas']-seed,np.arange(a,a+32))
   p=np.arange(32)[:,None]+a;h=t['labels']
   assert np.array_equal(h,paths[ix][:,2*(j//2):2*(j//2)+2])
   assert tuple(t['canales'])==NAMES
   v[p,h]=t['datos']
   prev[p,h]=t['pre'].transpose(0,2,1)
   now[p,h]=t['despues'].transpose(0,2,1)
   assert t['estados'].size==25
   comparisons+=int(t['estados'].sum())
 assert np.isfinite(v).all() and (v[...,0,:]>=0).all() and np.array_equal(v[...,0,:],np.rint(v[...,0,:]))
 assert (v[...,3:,:]>=0).all()
 x=v.reshape(64,2,2,3,4,5,1294)
 past,signal=currents(folder,seed)
 def select(d):
  s=d[np.arange(64)[:,None,None,None],np.arange(4)[None,:,None,None],cells[:,None,:4,:]]
  return s.reshape(64,2,2,4,35)
 pr=select(prev);nu=select(now)
 assert np.array_equal(pr|nu,past>0)
 for j,s in enumerate([slice(0,16),slice(16,24),slice(24,35)]):
  a=x[...,j,:,0,:]
  assert np.array_equal(a[...,:150].sum(-1)>0,pr[...,s].any(-1))
  assert np.array_equal(a[...,150:].sum(-1)>0,nu[...,s].any(-1))
 _,u,b=inputs(folder,seed)
 for j,z in [(0,u),(2,b)]:assert np.array_equal(split(x[...,j,:,0,:],166,678,16,True),z)
 return x,pr,nu,comparisons
def split(y,start,stop,width,summed=False):
 assert 0<=start<stop<=1294 and (stop-start)%width==0
 q=y[...,start:stop].astype(float).reshape(*y.shape[:-1],-1,width)
 return q.sum(-1) if summed else q.mean(-1)
def match(z,offset=0,center=False):
 # Unlike a fixed half-code, sign is identifiable directly from whole-group coincidence.
 a=z[...,0,:]-z[...,1,:];b=z[...,2,:]-z[...,3,:]
 if offset>0:a,b=a[...,:-offset],b[...,offset:]
 elif offset<0:a,b=a[...,-offset:],b[...,:offset]
 if center:
  a=a-a.mean(-1,keepdims=True)
  b=b-b.mean(-1,keepdims=True)
 x=(a*b).sum(-1)
 return x
def evaluate(x,key=IDEAL):
 v,c=eval0(x[...,None]*key)
 return v[['acierto','empates','dos','dos_mal']],c
def time_null(y,seed):
 rng=np.random.default_rng(seed+27729)
 blocks=np.broadcast_to(np.arange(8),y.shape[:3]+(8,))
 z=[]
 for _ in range(999):
  order=rng.permuted(blocks,axis=-1)
  o=(4*order[...,None]+np.arange(4)).reshape(y.shape[:3]+(1,32))
  u=y.copy()
  u[...,2:,:]=np.take_along_axis(y[...,2:,:],o,axis=-1)
  e=match(u)
  z.append(.5+.5*(np.sign(e)*np.array([1.,-1.])).mean(-1).mean(-1))
 return np.stack(z)
def assess(folder,dest):
 echo=[];cases=[];tests=[];baseline=[];qres=[];extra=[];ctrl=[];diag=[];disp=[]
 for seed in [88000,89000]:
  raw=read(folder,seed)
  if raw is None:continue
  x,pr,nu,n=raw
  refs={}
  queries=[(name,keys(t))for name,win,t in query(folder,seed)if win=='lectura_tarde']
  for j,zone in enumerate(ZONES):
   sl=[slice(0,16),slice(16,24),slice(24,35)][j]
   active=nu[...,sl];past=pr[...,sl]
   diag.append(dict(semilla=seed,zona=zone,celdas=active.size,previas=past.sum(),desde_presentacion=active.sum(),
     ninguna=(~(active|past)).sum(),solo_previas=(past&~active).sum(),estados_cotejados=n))
   for k,name in enumerate(NAMES):
    y=x[...,j,:,k,:]
    d=dict(semilla=seed,zona=zone,senal=name)
    for period,a,b,width in [('antes',6,150,16),('presentacion',166,678,16),('demora_1',694,894,10),
        ('demora_2',894,1294,16),('demora',694,1294,10)]:
     u=split(y,a,b,width,k==0)
     score=match(u);v,c=evaluate(score)
     label=dict(**d,periodo=period)
     echo.append(dict(**label,**stats0(v)))
     cases.append(dict(**label,**c))
     if k==0:
      A=u[...,:2,:].sum(-2);B=u[...,2:,:].sum(-2)
      disp.append(dict(**label,spikes=int(u.sum()),cualquier_grupo=((A+B).sum(-1)>0).sum(),ambos_lados=((A.sum(-1)>0)&(B.sum(-1)>0)).sum(),
          mismos_tramos=((A>0)&(B>0)).sum(),tramos=A.size,historias_con_coincidencia=((A>0)&(B>0)).any(-1).sum()))
     if period!='presentacion':continue
     refs[(j,k)]=v.acierto.to_numpy()
     for title,q in queries:
      z,t=evaluate(score,q)
      qres.append(dict(**d,pregunta=title,**stats0(z),**{'n_'+r:p for r,p in t.items()}))
     null=time_null(u,seed)
     m=null.mean(1)
     ctrl.append(dict(**d,acierto=v.acierto.mean(),promedio=m.mean(),p025=np.quantile(m,.025),p975=np.quantile(m,.975),
                      p_mayor_igual=(1+(m>=v.acierto.mean()).sum())/1000))
     for w in [1,2,4,8,16,32,64,128]:
      h=split(y,a,b,w,k==0)
      for centered in (False,True):
       for off in ([-8,-4,-2,-1,0,1,2,4,8] if w==16 else [0]):
        sc=match(h,off,centered)
        z,t=evaluate(sc)
        extra.append(dict(**d,tramo_ms=w,centrada=centered,desfase_ms=off*w,acierto=z.acierto.mean(),empate=z.empates.mean(),dos=z.dos.mean()))
    if k in (0,1,2,3):
     for start in range(70,775,8):
      u=split(y,start,start+512,16,k==0)
      v,c=evaluate(match(u))
      baseline.append(dict(**d,desde_ms=start,hasta_ms=start+512,acierto=v.acierto.mean(),empate=v.empates.mean()))
  for test,delta in [('Vd_azar',refs[2,1]-.5),('Vd_menos_disparos',refs[2,1]-refs[2,0])]:
   tests.append(dict(semilla=seed,prueba=test,**stats0(pd.DataFrame(dict(delta=delta))),p=exact(delta)))
 p=pd.DataFrame(tests)
 if len(p):
  ar=p.p.to_numpy();ix=np.argsort(ar)
  p['holm4']=np.minimum(1,np.maximum.accumulate(ar[ix]*(4-np.arange(len(ix))))[np.argsort(ix)])
 for tag,y in [('pruebas',p),('lectura',echo),('cuentas',cases),('dispersion',disp),('escalas',extra),
       ('pregunta',qres),('control',diag),('permutaciones',ctrl),('desplazar',baseline)]:
  save(dest,'subumbral_'+tag,y)
 if echo:
  print(p.round(7).to_string(index=False),flush=True)
  print(pd.DataFrame(echo).query("periodo=='presentacion'")[['semilla','zona','senal','acierto','empates','dos']].round(5).to_string(index=False))
 else: print('Se requieren cuatro pares completos por tanda')
if __name__=='__main__':assess(*map(Path,sys.argv[1:]))
