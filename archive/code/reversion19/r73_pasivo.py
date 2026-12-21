"""Separate exponentially decaying values from new impulses. The unit is a simulated architecture."""
from r73_retardo_lectura import layout,tags,data,metrics,Path,np,pd,sys,stats0
import math
def read(Q,seed,dt):
 fn=[Q/(f'retardo/antes{dt}_{seed}_{k}.npz' if dt else f'nuevas/cambio-normal_{seed}_{k}.npz')for k in tags(seed)]
 if not all(p.is_file()for p in fn):return None
 keys=['semillas','s_na']+(['recuento','labels'] if dt else [])
 out={k:[]for k in keys};dur=[]
 for p in fn:
  with np.load(p,allow_pickle=False)as v:
   for j in out:out[j].append(v[j])
   if dt:
    assert int(v['base'])+int(v['ventana'])==dt
    dur.append(int(v['ventana']))
 w={j:np.concatenate(y)for j,y in out.items()}
 assert np.array_equal(w['semillas'],np.arange(seed,seed+64))
 if dt:
  assert len(set(dur))==1 and np.array_equal(w['labels'],layout(seed)[1])
  w.update(duracion=dur[0])
 return w
def decay(x,ms):
 assert x.dtype==np.float32
 u=x.copy()
 q=np.float32(math.exp(-.125/450))
 for k in range(ms*8):np.multiply(u,q,out=u)
 return u
def indices(seed):
 u,labels=layout(seed)
 return [(k,u[:,:,col])for k,col in [('lectura',slice(24,None)),('todas35',slice(None)),('inicial16',slice(None,16)),('pista8',slice(16,24))]]
def take(u,ix):return u[np.arange(64)[:,None,None],ix]
def score(S,y):
 v=S.mean(2)
 old=v[np.arange(64)[:,None],y,np.arange(2)]
 alt=v[np.arange(64)[:,None],1-y,np.arange(2)]
 return old,alt
def stats(v):
 return stats0(pd.DataFrame({k:x.mean(axis=1)if x.ndim==2 else x for k,x in v.items()}))
def samples(q):
 r=q.n0.to_numpy();s=q.n1.to_numpy()
 diff=np.where(q.historia.to_numpy()==0,s-r,r-s)
 return ((np.sign(diff)+1.)*.5).reshape(64,2)
def run(Q,R):
 sanity=[];partition=[];sub=[];doses=[]
 for seed in [82000,83000]:
  ix,y=layout(seed)
  base=read(Q,seed,0)['s_na'];prev=base;passive=base;start=0;zall=np.zeros_like(base,bool);acc=np.zeros((64,2,2))
  for dt in (300,600,1200,1800,3600):
   a=read(Q,seed,dt)
   if a is None:break
   dur=dt-start
   assert dur==a['duracion']
   now=a['s_na'];w=decay(prev,dur);passive=decay(passive,dur)
   delta=now.astype(float)-w;full=now.astype(float)-passive
   lo=.12*np.exp(-dur/450);hi=.12
   assert np.min(delta)>=0 and np.min(full)>=0
   fired=delta>0
   assert np.min(delta[fired])>lo*.998
   zall|=fired
   assert np.array_equal(zall,full>0)
   act=a['recuento'][:,:2].astype(float)
   assert np.array_equal(act,np.rint(act));acc+=act
   contrib=take(delta,ix[:,:,24:]).sum(2)
   assert np.array_equal(contrib>0,act>0)
   assert np.array_equal(take(full,ix[:,:,24:]).sum(2)>0,acc>0)
   assert (contrib>=act*lo*.998).all()and(contrib<=act*hi*1.002).all()
   info=dict(semilla=seed,adicional_ms=dt,desde_segunda_ms=dt+600)
   sanity.append(dict(**info,previo=start,dt=dur,eps_positivo=delta[fired].min(),limite=lo,estados=now.size,
      excitadoras_activas=fired.sum(),excitadoras_alguna=zall.sum(),sin_actividad_red=(~zall.any(1)).sum(),
      espigas_lectores=int(act.sum()),espigas_acumuladas=int(acc.sum()),sin_actividad_lectura=(acc.sum(1)==0).sum(),
      cociente_min=(contrib[act>0]/act[act>0]).min(),cociente_max=(contrib[act>0]/act[act>0]).max()))
   tests={}
   for cond in ('original','suelo','media205','copiaSuelo'):
    d=data(Q,seed,dt,cond)
    if d is None:continue
    q=d[d.ventana=='lectura_tarde'].sort_values(['red','serie'])
    m,_=metrics(q);a0=samples(q)
    assert np.array_equal(a0.mean(1),m.acierto)
    tests[cond]=a0
   for zone,l in indices(seed):
    for typ,part,inc,hot in [('ultimo',w,delta,fired),('completo',passive,full,zall)]:
     past,past0=score(take(part,l).astype(float),y)
     new,new0=score(take(inc,l),y)
     old,alt=score(take(now,l).astype(float),y)
     assert np.allclose(old,past+new)and np.allclose(alt,past0+new0)
     freq,freq0=score(take(hot,l),y)
     active=(freq+freq0)>0
     w0=old-alt;z0=past-past0;n0=new-new0
     items=dict(total=old,total_otro=alt,pasiva=past,pasiva_otro=past0,nueva=new,nueva_otro=new0,dif=w0,dif_pasiva=z0,dif_nueva=n0,
      acierto_s=(np.sign(w0)+1)*.5,acierto_nueva=(np.sign(n0)+1)*.5,activo=freq,activo_otro=freq0,
      sin_impulso=(~active).astype(float),sin_dos=(~active.any(1)).astype(float))
     partition.append(dict(**info,zona=zone,periodo=typ,**stats(items)))
     if zone not in ('lectura','todas35'):continue
     if zone=='lectura':
      trials=acc if typ=='completo'else act
      assert np.array_equal(active,trials.sum(1)>0)
     for label,mask in [('ninguna',~active.any(1)),('una',active.sum(1)==1),('ambas',active.all(1)),
                        ('alguna',active.any(1)),('con',active),('sin',~active)]:
      for cond,s in tests.items():
       scores=s[mask];n=mask.sum()if mask.ndim==1 else mask.any(1).sum()
       if scores.size:
        rows=mask if mask.ndim==1 else mask.any(1)
        x=s.mean(1) if mask.ndim==1 else (s*mask).sum(1)/np.maximum(1,mask.sum(1))
        rng=np.random.default_rng(744810);b=x[rows][rng.integers(0,n,(5000,n))].mean(1)
        ci=np.quantile(b,[.025,.975]) if n>=2 else (np.nan,np.nan)
        sub.append(dict(**info,zona=zone,periodo=typ,subgrupo=label,control=cond,redes=n,ensayos=scores.size,
                    aciertos=(scores==1).sum(),errores=(scores==0).sum(),empates=(scores==.5).sum(),
                    acierto=scores.mean(),media_por_red=x[rows].mean(),li=ci[0],ls=ci[1],acierto_s=items['acierto_s'][mask].mean(),
                    dif_pasiva=z0[mask].mean(),dif_nueva=n0[mask].mean(),dif_total=w0[mask].mean()))
   prev=now;start=dt
 for k,v in [('recuento',sanity),('contribucion',partition),('acierto',sub)]:
  if v:
   p=R/f'r73_pasiva_{k}.tsv';u=p.with_suffix('.nuevo.tsv')
   pd.DataFrame(v).to_csv(u,index=False,sep='\t',lineterminator='\n');u.replace(p)
 print(pd.DataFrame(sanity).to_string(index=False),flush=True)
 if sub:print(pd.DataFrame(sub).query("zona=='lectura'and control=='suelo'and periodo=='completo'and subgrupo in ('ninguna','alguna','sin')")[['semilla','adicional_ms','subgrupo','redes','ensayos','acierto','acierto_s','dif_pasiva','dif_nueva']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
