"""Positive and negative controls for associative binding. All symbols and signals are synthetic."""
from r73_asociar_lectura import checked,stats0,Path,np,pd,sys
def events(q,win):
 z=q[q.ventana==win].sort_values(['red','orden','mapa'])
 assert len(z)==256
 assert np.array_equal(z.mapa,np.tile([0,1],128))
 assert np.array_equal(z.orden,np.tile([0,0,1,1],64))
 return z[['n'+str(j)for j in range(8)]].to_numpy(dtype=float).reshape(64,2,2,8)
def orders(seed):
 m=np.indices((64,2,2,2))
 r,a,b,c=m
 return a,b,c
def layout(seed):
 out=[];labels=[]
 for s in range(seed,seed+64):
  rng=np.random.default_rng(s+851017)
  p=rng.permutation(8)
  idx=np.random.default_rng(s).permutation(400)
  rng.permutation(idx[320:])
  out.append(np.stack([rng.permutation(idx[35*x:35*(x+1)])for x in p]))
  labels.append([np.random.default_rng(s+2002191+k*10000).permutation(2)for k in (0,1)])
 return np.stack(out),np.array(labels)
def oldstates(folder,seed):
 cells,labels=layout(seed)
 result={}
 for k in (0,1):
  base=100+(seed-84000)//100+2*k
  chunks=[]
  for j in (0,1):
   p=folder/f'antes_{seed}_{base+j}.npz'
   with np.load(p,allow_pickle=False)as f:
    assert np.array_equal(np.arange(seed+32*j,seed+32*(j+1)),f['semillas'])
    chunks.append(f['s_na'])
  x=np.concatenate(chunks).astype(float)
  x=np.take_along_axis(x,np.argsort(labels[:,k])[:,None,:],axis=2)
  for tag,cut in [('todas',slice(None)),('lectoras',slice(24,None)),('primeras',slice(16)),('reservadas',slice(16,24))]:
   q=x[np.arange(64)[:,None,None],cells[:,:4,cut]].mean(2).transpose(0,2,1)
   result.setdefault(tag,[]).append(q)
 return {k:np.stack(v,axis=1)for k,v in result.items()}
def normalize(r):
 n=np.linalg.norm(r,axis=-1,keepdims=True)
 return r/np.where(n>0,n,1.)
def eval0(m):
 # m = evidence for response 0 minus 1. Four histories by two queries per architecture.
 assert m.shape==(64,2,2,2)
 a,b,c=orders(84000);rel=(c^b);late=1^a^b
 d=np.where(abs(m)>1.e-10,m,0)
 z=d*(1-2*rel)
 u=(np.sign(z)+1)*.5
 avg=lambda x:x.reshape(64,-1).mean(1)
 both=(z>0).all(-1);wrong=(z<0).all(-1)
 swap=z.sum(-1);swap[abs(swap)<1.e-10]=0
 order=swap.sum(2)
 fixed=np.stack([swap[:,0,0]+swap[:,1,1],swap[:,0,1]+swap[:,1,0]],axis=-1)
 assert np.allclose(fixed.mean(1),order.mean(1))
 for h in (order,fixed):h[abs(h)<1.e-10]=0
 recent=d*(1-2*late)
 t=pd.DataFrame(dict(acierto=avg(u),empates=avg(z==0),reciente=avg((np.sign(recent)+1)*.5),dos=avg(both),dos_mal=avg(wrong),
    cambia=avg(both|wrong),igual=avg(d[:,:,:,0]*d[:,:,:,1]>0),combinacion=avg((np.sign(swap)+1)*.5),
    doble_clave_fija=avg((np.sign(order)+1)*.5),doble_respuesta_fija=avg((np.sign(fixed)+1)*.5),
    todas=both.all((1,2)).astype(float)))
 cnt=dict(pruebas=z.size,estrictas=(z>0).sum(),sin_diferencia=(z==0).sum(),incorrectas=(z<0).sum(),historias=both.size,
    dos_bien=both.sum(),dos_mal=wrong.sum(),mismo_ganador=(d[:,:,:,0]*d[:,:,:,1]>0).sum(),ambos_empate=(d==0).all(-1).sum())
 return t,cnt
def product(K,V,X,restricted):
 if restricted:K=K[...,:2];X=X[...,:2];V=V[...,2:4]
 else:V=V.copy()
 u=normalize(X);q=normalize(K);r=normalize(V)
 values=range(2) if restricted else [2,3]
 P=r[...,values];z=u@q.swapaxes(-1,-2)
 T=z@P;B=z@P[...,::-1,:]
 assert np.allclose(T,u@(q.swapaxes(-1,-2)@P))
 weights=np.repeat(z.mean(-1,keepdims=True),2,axis=-1)
 avg=weights@P
 return {'enlace':T,'cruzado':B,'promedio':avg}
def run(folder,out):
 rows=[];counts=[];delta=[];tests=[];old=[]
 for seed in [84000,85000]:
  root=checked(folder,seed,'base')
  if root is None:continue
  direct=lambda k:np.eye(8)[k]
  a,b,c=orders(seed)
  E0=direct(a^c);V0=direct(2+(a^c^b));Q=direct(c)
  E1=np.stack([events(root,w)for w in ('primera','segunda')],axis=-2)
  V1=np.stack([events(root,w)for w in ('respuesta1','respuesta2')],axis=-2)
  res={}
  def record(m,name,task,mode,rev,resp):
   h=dict(semilla=seed,entrada=name,lectura=task,grupos=mode,control=rev,consulta=resp)
   z,n=eval0(m)
   rows.append(dict(**h,**stats0(z)));counts.append(dict(**h,**n))
   res[name,task,mode,rev,resp]=z
   return z
  obs=[('ideal',Q)]
  for mode,k0,k1 in [('sola_original','sola0','sola1'),('sola_suelo','suelosola0','suelosola1'),('asistida_original','base','q1'),('asistida_suelo','fijar0','fijar1'),('ausente','neutra0','neutra1')]:
   v,w=(checked(folder,seed,k)for k in (k0,k1))
   if v is None or w is None:continue
   for win in ('lectura','lectura_breve','lectura_tarde'):
    h=np.stack([events(v,win),events(w,win)],axis=-2)
    if mode=='ausente':assert np.array_equal(h[...,0,:],h[...,1,:])
    d=h[...,2]-h[...,3]
    z=record(d,'circuito',win,'salida','directo',mode)
    if mode=='ausente':assert np.all(z.acierto==.5)
    if win=='lectura':obs.append((mode,h))
  for area,t in oldstates(folder,seed).items():
   kc=t[...,1]-t[...,0];vc=t[...,3]-t[...,2]
   s=np.sign(kc*vc)
   # If the signs agree, ask A -> B. Otherwise A -> D.
   m=s[...,None]*(1-2*c)
   v=record(m,'orden_S',area,'cuatro','rango','ideal')
   old.append(dict(semilla=seed,zona=area,ultima_clave=np.mean((np.sign(kc)*(1-2*a[...,0])+1)*.5),
     ultima_respuesta=np.mean((np.sign(vc)*(1-2*(a^b)[...,0])+1)*.5),dos=v.dos.mean()))
  for origin,keys,answers in [('ideal',E0,V0),('real',E1,V1),('clave_ideal',E0,V1),('valor_ideal',E1,V0)]:
   for qname,q in obs:
    for restrict in (True,False):
     same='rol'if restrict else'ocho'
     for style,A in product(keys,answers,q,restrict).items():
      z=record(A[...,0]-A[...,1],origin,'producto',same,style,qname)
      if origin=='ideal'and qname=='ideal':
       assert np.all(z.acierto==dict(enlace=1.,cruzado=0.,promedio=.5)[style])
      if style=='promedio':assert np.all(z.dos==0.)
     if origin=='real'and qname!='ideal':
      m=res[origin,'producto',same,'enlace',qname]
      for ref in ('cruzado','promedio'):
       delta.append(dict(semilla=seed,grupos=same,consulta=qname,control=ref,**stats0(m-res[origin,'producto',same,ref,qname])))
  # Timing alone with last-cue and last-response labels available by design.
  z=record((1-2*c)*(1-2*(1-a))*(1-2*((1-a)^b)),'orden_conocido','inicial','cuatro','rango','ideal')
  assert np.all(z.acierto==1.)and np.all(z.todas==1.)
 for k,w in [('resultados',rows),('cuentas',counts),('contrastes',delta),('orden',old)]:
  p=out/f'r73_producto_{k}.tsv';u=p.with_suffix('.nuevo.tsv');pd.DataFrame(w).to_csv(u,sep='\t',index=False,lineterminator='\n');u.replace(p)
 a=pd.DataFrame(rows)
 print(pd.DataFrame(old).round(5).to_string(index=False),flush=True)
 print(a.query("entrada=='real' and control=='enlace' and consulta in ('sola_original','ideal','sola_suelo')")[['semilla','consulta','grupos','acierto','li_acierto','ls_acierto','dos','combinacion','doble_respuesta_fija']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
