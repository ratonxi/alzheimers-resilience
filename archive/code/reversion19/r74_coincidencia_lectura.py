"""Independent scoring for the countable, whole-group association challenge."""
from r74_matriz import inputs,query,accumulator,save,keys,reference,counts,gather,design,Path,np,pd,sys,stats0,eval0,exact,tags
def currents(folder,seed):
 cells,labels=design(seed)
 d=np.zeros((64,4,400));m=np.zeros((64,4,4,32))
 for j,k in enumerate(tags(seed)):
  start=(j%2)*32;ix=slice(start,start+32)
  with np.load(folder/f'antes_{seed}_{k}.npz',allow_pickle=False) as t:
   assert np.array_equal(t['semillas']-seed,np.arange(start,start+32))
   p=np.arange(32)[:,None]+start;h=t['labels']
   assert np.array_equal(h,labels[ix][:,2*(j//2):2*(j//2)+2])
   d[p,h]=t['s_na'].transpose(0,2,1)
   m[p,h]=t['datos'].transpose(0,3,1,2)
 assert np.all((m==1)|(m==-1))and np.array_equal(m[:,:2],-m[:,2:])and np.array_equal(m[:,:,0::2],-m[:,:,1::2])
 assert np.array_equal(m[:,0,:2],m[:,1,:2])
 assert np.array_equal(m[:,0,:,:8],m[:,1,:,:8])and np.array_equal(m[:,0,:,-8:],m[:,1,:,-8:])
 assert np.array_equal(m[:,0,2:,8:24],-m[:,1,2:,8:24])
 # Direct counts from the stored binary mask, independent of collision definition in the generator.
 for k,raw in enumerate(m):
  rng=np.random.default_rng(seed+k+19212026)
  up=rng.choice([-1,1],size=8);a=rng.permutation([1,-1]);b=rng.permutation([1,-1])
  central=rng.permutation([1,1,1,-1])
  for code,signals in enumerate(raw):
   emitted=(signals>0).astype(int)
   assert np.all(emitted.sum(0)==2) and np.all(emitted.sum(1)==16) and np.all(emitted@np.arange(32)==248)
   rel=np.r_[a,central*(1-2*(code%2)),b]
   assert np.array_equal(signals[0,::4],up*(1-2*(code//2)))
   assert np.array_equal(signals[0,::4]*signals[2,::4],rel)
   assert np.all(emitted.reshape(4,8,4).sum(-1)==2) and np.all(emitted.reshape(4,8,4)@np.arange(4)==3)
   for i in (0,1):
    for j in (0,1):
     answer=np.count_nonzero(emitted[i]&emitted[j+2])
     assert answer==(10 if i^j==code%2 else 6)
   # A and C and their complements have the same integrated pulse count and centroid in each block.
 state=d[np.arange(64)[:,None,None,None],np.arange(4)[None,:,None,None],cells[:,None,:4,:]]
 assert state.shape==(64,4,4,35)
 return state.reshape(64,2,2,4,35),((m.reshape(64,2,2,4,32)+1)*.5)
def magnitude(W):
 assert W.shape==(64,2,2,2,2)
 return W[...,0,0]-W[...,1,0]+W[...,1,1]-W[...,0,1]
def evidence(x):
 W=accumulator(x)
 z=magnitude(W)
 r=(x[...,0,:]-x[...,1,:])*(x[...,2,:]-x[...,3,:])
 assert np.array_equal(z,r.sum(-1))
 return z
def state_sign(q):
 return np.sign(q[...,0]-q[...,1])*np.sign(q[...,2]-q[...,3])
def run(folder,out):
 tests=[];full=[];controls=[];check=[];support=[];keyref=[];null=[];sensitivity=[]
 ideal=np.broadcast_to([1.,-1.],(64,2,2,2))
 for seed in [88000,89000]:
  g=gather(folder,seed,'base')
  if g is None:continue
  def record(m,source,prompt='ideal',win='formacion',primary=False,extra=None):
   v,c=eval0(m);v=v.drop(columns=['reciente','doble_clave_fija','doble_respuesta_fija'])
   title=dict(semilla=seed,fuente=source,pregunta=prompt,ventana=win)
   meta={**title,**stats0(v)}
   if extra:meta.update(extra)
   full.append(meta);support.append(dict(**title,**c))
   if primary:tests.append(dict(**meta,p=exact(2*(v.acierto-.5))))
   return v
  s,x=currents(folder,seed)
  assert np.all(abs(evidence(x))==8)
  y=record(evidence(x)[...,None]*ideal,'entradas')
  assert y.acierto.eq(1.).all()
  for name,k in [('iniciales',slice(None,16)),('lectoras',slice(24,None)),('todas35',slice(None)),('consulta',slice(16,24))]:
   record(state_sign(s[...,k].mean(-1))[...,None]*ideal,'orden_S_'+name)
  for t in range(8):
   v=x[...,4*t:4*(t+1)]
   b=((v[...,0,:]-v[...,1,:])*(v[...,2,:]-v[...,3,:])).sum(-1)
   r,c=eval0(b[...,None]*ideal)
   if t in (0,1,6,7):assert r.acierto.eq(.5).all()
   controls.append(dict(semilla=seed,bloque=t+1,**stats0(r[['acierto','empates','dos']])))
  recent=(x*np.arange(32)).max(axis=-1)
  last=state_sign(recent)
  y=record(last[...,None]*ideal,'orden_final')
  assert y.acierto.eq(.5).all()
  c=gather(folder,seed,'control')
  if c is not None:
   a=g[g.ventana.str.startswith('lectura')].reset_index(drop=True).drop(columns='condicion')
   pd.testing.assert_frame_equal(a,c.drop(columns='condicion'),check_exact=True)
   check.append(dict(semilla=seed,filas=len(a),comparaciones=a.size))
  _,direct,indirect=inputs(folder,seed)
  rng=np.random.default_rng(seed+615929)
  # Shuffle the same temporal bins of B and D. Also randomize their order as eight intact blocks.
  v=rng.permuted(np.broadcast_to(np.arange(32),(64,2,2,32)),axis=-1)
  blk=rng.permuted(np.broadcast_to(np.arange(8),(64,2,2,8)),axis=-1)
  shift=(4*blk[...,None]+np.arange(4)).reshape(v.shape)
  scores={}
  for k,z in [('entradas16',direct),('lectoras11',indirect)]:
   W=accumulator(z);scores[k]=evidence(z)
   scores[k+'_tiempo']=magnitude(accumulator(z,shuffle=v))
   scores[k+'_bloques']=magnitude(accumulator(z,shuffle=shift))
   scores[k+'_aleatoria']=magnitude(reference(seed,W))
   for j in range(8):
    zz=z.copy();zz[...,4*j:4*(j+1)]=0
    a,b=eval0(evidence(zz)[...,None]*ideal)
    sensitivity.append(dict(semilla=seed,fuente=k,sin_bloque=j+1,**stats0(a[['acierto','empates','dos']])))
  for name,win,q in [('ideal','formacion',None)]+list(query(folder,seed)):
   if q is None:key=ideal
   else:
    key=keys(q)
    correct=.5+.5*key*ideal
    keyref.append(dict(semilla=seed,pregunta=name,ventana=win,acierto_clave=correct.mean(),
      dos_claves=(correct==1).all(-1).mean(),empate=(key==0).mean(),sin_clave=(q[...,:2].sum(-1)==0).mean()))
    native=q[...,2]-q[...,3]
    aux=dict(sin_espigas=np.mean(q[...,2:4].sum(-1)==0),ninguna_activa=np.mean(q.sum(-1)==0),
      tasa_respuestas=q[...,2:4].mean()/(.011*{'lectura':250,'lectura_breve':200,'lectura_tarde':400}[win]))
    record(native,'directa',name,win,primary=win=='lectura_tarde'and name.startswith('sola'),extra=aux)
    record(-native,'inversa',name,win)
   for k,x0 in scores.items():
    record(x0[...,None]*key,k,name,win)
   # Expected performance across all four choices of an independent trace of this architecture.
   a=scores['entradas16'].reshape(64,4)
   chance=[eval0(a[:,j,None,None,None]*key)[0].acierto.to_numpy()for j in range(4)]
   null.append(dict(semilla=seed,pregunta=name,ventana=win,**stats0(pd.DataFrame(dict(acierto=np.mean(chance,axis=0))))))
 p=pd.DataFrame(tests)
 if len(p):
  assert len(p)<=4
  a=p.p.to_numpy();ix=np.argsort(a)
  p['holm4']=np.minimum(1,np.maximum.accumulate(a[ix]*(4-np.arange(len(ix))))[np.argsort(ix)])
 for tag,y in [('pruebas',p),('lectura',full),('cuentas',support),('bloques',controls),('control',check),('clave',keyref),('azar',null),('retirada',sensitivity)]:
  save(out,'coincidencia_'+tag,y)
 if full:
  f=pd.DataFrame(full)
  print(f.query("fuente in ('entradas','entradas16','lectoras11','directa','entradas16_bloques','entradas16_aleatoria') and ventana in ('lectura_tarde','formacion')")[['semilla','pregunta','fuente','acierto','empates','dos','dos_mal']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
