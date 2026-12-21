"""Independent decoder for the balanced simultaneous signal task."""
from pathlib import Path
import numpy as np,pandas as pd,sys
from r73_producto import eval0
from r73_nuevas_lectura import stats0
from r73_dividir_lectura import exact
def coords(k):
 r=np.random.default_rng(k+851017)
 order=r.permutation(8);pool=np.random.default_rng(k).permutation(400)
 r.permutation(pool[320:])
 cells=np.stack([r.permutation(pool[j*35:j*35+35])for j in order])
 return cells,np.random.default_rng(k+3907131).permutation(4)
def design(seed):
 layout=np.stack([coords(k)[0]for k in range(seed,seed+64)])
 lab=np.stack([coords(k)[1]for k in range(seed,seed+64)])
 return layout,lab
def tags(seed):return np.arange(120,124)+(seed-86000)//100
def gather(folder,seed,tag):
 f=[folder/f'{tag}_{seed}_{i}.parquet'for i in tags(seed)]
 if not all(q.is_file()for q in f):return
 x=pd.concat([pd.read_parquet(q)for q in f],ignore_index=True)
 assert not x.duplicated(['red','fase','mapa','ventana']).any()
 assert np.array_equal(x.objetivo,2+(x.mapa^x.consulta))
 assert np.array_equal(tags(seed)[0]+(x.red-seed)//32+2*(x.serie//2),x.ruido)
 assert np.array_equal(design(seed)[1][x.red-seed,x.serie],x.mapa+2*x.fase)
 assert len(x)==64*4*(39 if tag=='base'else 3)
 return x.sort_values(['red','fase','mapa','ventana']).reset_index(drop=True)
def snapshots(folder,seed):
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
 y=np.array([1. if int(k).bit_count()%2==0 else -1. for k in range(32)])
 assert np.array_equal(m[:,0,0],np.broadcast_to(y,(64,32)))
 assert np.all((m==1)|(m==-1))
 assert np.array_equal(m[:,0,0],m[:,1,0])and np.array_equal(m[:,0,2],-m[:,1,2])
 assert np.array_equal(m[:,:2],-m[:,2:])and np.array_equal(m[:,:,0::2],-m[:,:,1::2])
 assert np.array_equal(m[:,0,1],m[:,1,1])and np.array_equal(m[:,0,3],-m[:,1,3])
 assert all(np.all(m@(np.arange(32,dtype=np.int64)**j)==0)for j in range(5))
 state=d[np.arange(64)[:,None,None,None],np.arange(4)[None,:,None,None],cells[:,None,:4,:]]
 assert state.shape==(64,4,4,35)
 return state.reshape(64,2,2,4,35),m.reshape(64,2,2,4,32)
def counts(x,win,k='n'):
 t=x.loc[x.ventana==win]
 assert len(t)==256 and np.array_equal(t.mapa,np.tile([0,1],128))
 return t[[k+str(j)for j in range(8)]].to_numpy(dtype=float).reshape(64,2,2,8)
def two(v):
 assert v.shape==(64,2,2,4,32)
 out=v[...,:2,:]@v[...,2:,:].swapaxes(-2,-1)
 return out[...,0]-out[...,1]
def direct(d):
 assert d.shape==(64,2,2,4)
 # compare the relative magnitudes in keys and values. Equal magnitudes give a tie.
 z=np.sign(d[...,0]-d[...,1])*np.sign(d[...,2]-d[...,3])
 return np.stack((z,-z),axis=-1)
def evaluate(folder,out):
 tests=[];answer=[];support=[];pattern=[];validation=[]
 for seed in [86000,87000]:
  g=gather(folder,seed,'base')
  if g is None:continue
  def record(m,source,prompt,win=None,primary=False,extra=None):
   scores,c=eval0(m);scores=scores.drop(columns=['reciente','doble_clave_fija','doble_respuesta_fija'])
   title=dict(semilla=seed,fuente=source,pregunta=prompt,ventana=win or 'formacion')
   meta={**title,**stats0(scores)}
   if extra:meta.update(extra)
   answer.append(meta);support.append(dict(**title,**c))
   if primary:tests.append(dict(**meta,p=exact(2*(scores.acierto-.5))))
   return scores
  s,data=snapshots(folder,seed)
  # Exact ideal controls, where all four whole-group envelopes are equal.
  for chan,k in [(direct(np.ones(s.shape[:-1])),'orden_entrada'),(two(data),'codigo_entrada')]:
   v=record(chan,k,'ideal')
   if k=='orden_entrada':assert (v.acierto==.5).all() and (v.empates==1).all()
   else:assert (v.todas==1).all()
  for k,cut in [('todas',slice(None)),('lectoras',slice(24,None)),('iniciales',slice(0,16)),('pregunta',slice(16,24))]:
   t=direct(s[...,cut].mean(-1))
   record(t,'orden_S_'+k,'ideal')
  d=s[...,:8].mean(-1)-s[...,8:16].mean(-1)
  t=d[...,:2]*(d[...,2:3]-d[...,3:4])
  record(t,'mitades_S','ideal')
  r=np.stack([counts(g,'tramo'+str(i),'h')for i in range(32)],axis=-1)
  z=(r[...,::2,:]-r[...,1::2,:])
  ref=two(z)
  record(ref,'mitades_disparos','ideal')
  ref2=two(z-z.mean(-1,keepdims=True))
  record(ref2,'mitades_centradas','ideal')
  global0=np.stack([counts(g,'tramo'+str(i))[:,:,:,:4]for i in range(32)],axis=-1)
  record(two(global0-global0.mean(-1,keepdims=True)),'grupo_lectoras','ideal')
  hit=(1+np.sign(z*data))*.5
  pattern.append(dict(semilla=seed,celdas_por_mitad=8,tramos=z.size,emparejadas=(np.sign(z)==data).sum(),
       silencio_mitades=(r[...,::2,:]+r[...,1::2,:]==0).sum(),sin_diferencia=(z==0).sum(),coincidencia=hit.mean(),
       coincidencia_un_tramo_despues=((1+np.sign(z[...,1:]*data[...,:-1]))*.5).mean()))
  repl=gather(folder,seed,'control')
  if repl is not None:
   a=g[g.ventana.str.startswith('lectura')].reset_index(drop=True)
   pd.testing.assert_frame_equal(a.drop(columns='condicion'),repl.drop(columns='condicion'),check_exact=True)
   validation.append(dict(semilla=seed,filas=len(a),comparaciones=len(a)*(len(a.columns)-1)))
  for name,k0,k1 in [('sola_original','base','q1'),('sola_suelo','fijar0','fijar1'),('asistida_original','asis0','asis1'),('asistida_suelo','asisf0','asisf1')]:
   q,r=gather(folder,seed,k0),gather(folder,seed,k1)
   if q is None or r is None:continue
   assert q.consulta.eq(0).all() and r.consulta.eq(1).all()
   for win in ('lectura','lectura_breve','lectura_tarde'):
    g2=np.stack([counts(t,win)for t in (q,r)],axis=-2)
    raw=g2[...,2]-g2[...,3]
    meta=dict(sin_espigas=np.mean(g2[...,2:4].sum(-1)==0),ninguna_activa=np.mean(g2.sum(-1)==0),
      tasa_respuestas=g2[...,2:4].mean()/(.011*{'lectura':250,'lectura_breve':200,'lectura_tarde':400}[win]))
    record(raw,'directa',name,win,primary=win=='lectura_tarde'and name.startswith('sola'),extra=meta)
    record(-raw,'inversa',name,win)
    # A and C are literal cues. An ideal input labels which query it is.
    cur=g2[...,0]-g2[...,1]
    key_correct=(1+np.sign(cur)*np.array([1,-1]))*.5
    pattern.append(dict(semilla=seed,pregunta=name,ventana=win,acierto_clave=key_correct.mean(),dos_claves=(key_correct==1).all(-1).mean(),
       clave_empate=(cur==0).mean(),silencio_claves=(g2[...,:2].sum(-1)==0).mean()))
    if win=='lectura':
     estimated=np.where(cur>0,ref[...,0,None],np.where(cur<0,ref[...,1,None],0.))
     record(estimated,'codigo_y_clave_estimada',name,win)
     rec=np.where(cur>0,ref2[...,0,None],np.where(cur<0,ref2[...,1,None],0.))
     record(rec,'centrado_y_clave_estimada',name,win)
 p=pd.DataFrame(tests)
 if len(p):
  a=p.p.to_numpy();ix=np.argsort(a)
  p['holm4']=np.minimum(1,np.maximum.accumulate(a[ix]*(4-np.arange(len(ix))))[np.argsort(ix)])
 for tag,y in [('pruebas',p),('resultados',answer),('cuentas',support),('controles',pattern),('repeticion',validation)]:
  if len(y):
   f=out/f'r74_enlace_{tag}.tsv';tmp=f.with_suffix('.nuevo.tsv');pd.DataFrame(y).to_csv(tmp,sep='\t',index=False,lineterminator='\n');tmp.replace(f)
 if answer:print(pd.DataFrame(answer).query("pregunta=='ideal' or fuente=='codigo_y_clave_estimada' or (fuente=='directa' and ventana=='lectura_tarde')")[['semilla','fuente','pregunta','acierto','li_acierto','ls_acierto','dos','empates']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':evaluate(*map(Path,sys.argv[1:]))
