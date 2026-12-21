"""An external array retaining four entries across the delay. It is not part of the simulator."""
from r74_enlace_lectura import counts,gather,design,Path,np,pd,sys,stats0,eval0,exact,tags
def save(out,k,r):
 if not len(r):return
 f=out/f'r74_{k}.tsv';tmp=f.with_suffix('.nuevo.tsv');pd.DataFrame(r).to_csv(tmp,index=False,sep='\t',lineterminator='\n');tmp.replace(f)
def inputs(folder,seed):
 g=gather(folder,seed,'base')
 if g is None:return
 h=np.stack([counts(g,'tramo'+str(i),'h')for i in range(32)],axis=-1)
 full=h[...,::2,:]+h[...,1::2,:]
 signed=h[...,::2,:]-h[...,1::2,:]
 silent=np.stack([counts(g,'tramo'+str(i))[...,:4]for i in range(32)],axis=-1)
 return signed,full,silent
def query(folder,seed):
 for name,a,b in [('sola_original','base','q1'),('sola_suelo','fijar0','fijar1'),('asistida_original','asis0','asis1'),('asistida_suelo','asisf0','asisf1')]:
  u,v=gather(folder,seed,a),gather(folder,seed,b)
  if u is None or v is None:continue
  assert u.consulta.eq(0).all()and v.consulta.eq(1).all()
  for win in ('lectura','lectura_breve','lectura_tarde'):
   p=np.stack([counts(t,win)for t in (u,v)],axis=-2)
   yield name,win,p
def keys(q):return np.sign(q[...,0]-q[...,1])
def accumulator(x,center=False,shuffle=None):
 # Shape = batch x 4 groups x time. Never receives map or identity of tested association.
 assert x.shape[-2:]==(4,32)
 a,b=x[...,:2,:],x[...,2:,:]
 if shuffle is not None:b=np.take_along_axis(b,shuffle[...,None,:],axis=-1)
 total=np.zeros(a.shape[:-2]+(2,2))
 for j in range(32):total+=a[...,j,None]*b[...,None,:,j]
 if center:total-=a.sum(-1)[...,None]*b.sum(-1)[...,None,:]/32.
 u=a-a.mean(-1,keepdims=True)if center else a
 v=b-b.mean(-1,keepdims=True)if center else b
 assert np.allclose(total,u@v.swapaxes(-1,-2),rtol=0,atol=1.e-10)
 return total
def combine(W,q):
 assert W.shape==(64,2,2,2,2)
 # No ideal question, labels or information about the displayed words in this function.
 y=W[...,0]-W[...,1]
 return np.where(q==0.,0.,np.where(q>0.,y[...,0,None],y[...,1,None]))
def calibrate(seed,W):
 rng=np.random.default_rng(seed+2701333)
 orientation=rng.choice([-1,1],(64,1,1,1,1))
 hidden=orientation*W
 _,seq=design(seed);given=seq[:,0]
 ix=np.arange(64);a=given//2;b=given%2
 # One example (A and its answer) for each architecture. Its entire history is left out.
 displayed=hidden[ix,a,b,0,b]-hidden[ix,a,b,0,1-b]
 value=np.sign(displayed)
 allowed=np.ones((64,2,2),bool);allowed[ix,a,b]=False
 return hidden,hidden*value[:,None,None,None,None],allowed
def partial(r,mask):
 x=r.reshape(64,4,2)[mask.reshape(64,4)].reshape(64,3,2)
 q=np.indices((64,2,2,2));labels=q[2]^q[3]
 truth=labels[mask].reshape(64,3,2)
 z=x*(1-2*truth)
 v=.5+.5*np.sign(z)
 p=pd.DataFrame(dict(acierto=v.mean((1,2)),empates=(v==.5).mean((1,2)),dos=(v==1).all(2).mean(1),dos_mal=(v==0).all(2).mean(1)))
 return p,dict(pruebas=v.size,historias=v.size//2,estrictas=(v==1).sum(),sin_diferencia=(v==.5).sum(),
   incorrectas=(v==0).sum(),dos_bien=(v==1).all(2).sum(),dos_mal=(v==0).all(2).sum())
def reference(seed,W):
 # One random permutation per architecture independent of labels. Also use all four candidate histories equally.
 seq=np.random.default_rng(seed+14389).permuted(np.broadcast_to(np.arange(4),(64,4)),axis=1)
 out=W.reshape(64,4,2,2)[np.arange(64)[:,None],seq].reshape(W.shape)
 assert np.all(np.sort(seq,axis=1)==np.arange(4))
 return out
def test(folder,out):
 rows=[];support=[];null=[]
 for seed in [86000,87000]:
  z,g,l=inputs(folder,seed)
  rng=np.random.default_rng(seed+86134)
  perm=rng.permuted(np.broadcast_to(np.arange(32),(64,2,2,32)),axis=-1)
  W=accumulator(z);U=accumulator(g);L=accumulator(l)
  a,b,sub=calibrate(seed,W)
  matrices={'firmada':W,'suma':U,'centrada':accumulator(g,True),'lectoras':L,'invierte':-W,
    'tiempos':accumulator(z,False,perm),'otra':reference(seed,W),'sin_calibrar':a,'calibra':b}
  for name,win,q in [('ideal','formacion',np.broadcast_to([1.,-1.],(64,2,2,2)))]+[(name,win,keys(p))for name,win,p in query(folder,seed)]:
   for label,V in matrices.items():
    m=combine(V,q)
    if label in ('sin_calibrar','calibra'):s,c=partial(m,sub)
    else:s,c=eval0(m)
    meta=dict(semilla=seed,control=label,pregunta=name,ventana=win)
    rows.append(dict(**meta,**stats0(s[['acierto','empates','dos','dos_mal']])))
    support.append(dict(**meta,**c))
    if label=='firmada'and name=='ideal':assert s.acierto.eq(1.).all()
    if label=='invierte'and name=='ideal':assert s.acierto.eq(0.).all()
    if label=='calibra'and name=='ideal':assert s.acierto.eq(1.).all()
   vals=[];tt=[]
   for j in range(4):
    wx=np.broadcast_to(W.reshape(64,4,2,2)[:,j,None,None],W.shape)
    s,c=eval0(combine(wx,q));vals.append(s.acierto);tt.append(s.dos)
   w=pd.DataFrame(dict(acierto=np.mean(vals,axis=0),dos=np.mean(tt,axis=0)))
   null.append(dict(semilla=seed,pregunta=name,ventana=win,**stats0(w)))
   assert w.acierto.eq(.5).all()
 save(out,'polaridad_lectura',rows);save(out,'polaridad_cuentas',support);save(out,'polaridad_ajena',null)
 v=pd.DataFrame(rows)
 print(v.query("pregunta=='sola_original' and ventana=='lectura_tarde'")[['semilla','control','acierto','empates','dos','dos_mal']].round(5).to_string(index=False))
if __name__=='__main__':test(*map(Path,sys.argv[1:]))
