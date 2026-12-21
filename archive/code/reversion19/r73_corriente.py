"""Control factorial a partir de las instantáneas de la red. Solo estados sintéticos."""
from r72_local import *
import r71_historias as hist
import torch
from contextlib import contextmanager
CONDS=['control','sin205','sin80','suelo','media205','inter205','inter80','mediaS','mediaS50','inter8050','inter20550']
def variant(mode):
 assert mode in CONDS
 if mode=='control':return hist.init()
 original=hist.code
 def modify():
  x=original()
  ref='ip = 80.0 * (1.0 - d_atp) * (s_na / (s_na + 0.35)) - 205.0 * d_atp'
  assert x.count(ref)==1
  d='d_floor'if mode in ('sin205','suelo')else'd_atp'
  k='d_floor'if mode in ('sin80','suelo')else'd_atp'
  if mode=='media205':d='d_atp.mean(dim=1,keepdim=True)'
  first=f'80.0 * (1.0 - {k}) * (s_na / (s_na + 0.35))'
  second=f'205.0 * {d}'
  if mode.startswith(('mediaS','inter')):
   fin=22000 if mode.endswith('50')else 23600
   if mode.startswith('mediaS'):
    v='s_na.mean(dim=2,keepdim=True)'
    s=first.replace('s_na',v)
    first=f'({s} if t<{fin} else {first})'
   if mode.startswith('inter80'):first=f'(({first}).flip([2]) if t<{fin} else {first})'
   if mode.startswith('inter205'):second=f'(({second}).flip([2]) if t<{fin} else {second})'
  return x.replace(ref,f'ip = {first} - {second}')
 hist.code=modify
 try:return hist.init()
 finally:hist.code=original
def measure(gr,n,p,group,mode,seed,ci):
 base=folder/'historias';u=state(base/'estados'/f'{group}-normal_{seed}_{ci}.npz',n)
 pars=dict(p,quitar=False,copiar=[],entrada=u)
 data=gr['simulate_paired_arm_chunk'](n,pars,'sust',ci)['lectura']
 q=pd.read_parquet(base/f'{group}-normal-ninguna_{seed}_{ci}.parquet')
 out=[]
 for label,lo,hi in spans(None)[-3:]:
  for j,old in enumerate([0,4]):
   w=pd.DataFrame(data[label][0][:,:,j],columns=['e'+str(k)for k in range(8)])
   assert np.isfinite(w.to_numpy()).all()
   if mode=='control':
    b=q[q.historia.eq(old)&q.ventana.eq(label)].set_index('red').loc[n['seeds']]
    assert np.array_equal(b[w.columns].to_numpy(),w.to_numpy())
   w['red']=n['seeds'];w['grupo']=group;w['copia']=mode;w['historia']=old;w['ruido']=ci
   w['ventana']=label;w['inicio_ms']=lo/8.;w['fin_ms']=hi/8.
   out.append(w)
 return pd.concat(out,ignore_index=True)
def experiment(sets):
 dest=folder/'historias'/'corriente';dest.mkdir(exist_ok=True)
 params,_=config()
 nets={}
 for s in sets:
  seed,group,mode=s.split('-');seed=int(seed)
  assert seed in (80000,81000)and mode in CONDS
  # The source initialiser configures PyTorch inter-op threads once for the process.
  real=torch.set_num_interop_threads
  if nets:torch.set_num_interop_threads=lambda x:None
  try:g=variant(mode)
  finally:torch.set_num_interop_threads=real
  if seed not in nets:nets[seed]=g['build_architectures'](list(range(seed,seed+64)))
  net=nets[seed]
  for i in [0,1]:
   ci=i if seed==80000 else 40+i
   f=dest/f'{group}-normal-{mode}_{seed}_{ci}.parquet'
   if f.exists():
    assert len(pd.read_parquet(f))==192
    continue
   now=time.monotonic();print('Inicio',f.name,flush=True)
   n=make(g['slice_arch'](net,i*32,(i+1)*32),False)
   x=measure(g,n,params[group],group,mode,seed,ci)
   assert len(x)==192
   tmp=f.with_suffix('.tmp');x.to_parquet(tmp,index=False);tmp.replace(f)
   print('Hecho',f.name,round(time.monotonic()-now,1),'s',flush=True)
if __name__=='__main__':experiment(sys.argv[1:])
