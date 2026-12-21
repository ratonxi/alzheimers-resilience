"""Cohortes de redes sintéticas no usadas en R7.1/2. Estímulos disjuntos y ruido entre historias independiente."""
from r71_historias import config,folder,STATES,spans
from r71_geometria import state
import r71_historias as hist
import numpy as np,pandas as pd,sys,time,torch
DEST=folder/'historias'/'nuevas'
def change(s,a,b):
 assert s.count(a)==1,(a,s.count(a))
 return s.replace(a,b)
def code(orig):
 s=orig()
 for x in ('E','PV','SST'):
  s=change(s,'torch.randn((B, N_'+x+'), generator=gen)','torch.randn((B, N_'+x+', 2), generator=gen)')
 assert s.count(').unsqueeze(-1)')>=3
 for k in ('ibge','ibgpv','ibgsst'):s=change(s,k+').unsqueeze(-1)',k+')')
 s=change(s,'# Paired identical noise realization across partial & lure (and across arms via identical generator seed)',
         '# Independent draws for both histories. Identical noise across parameter conditions for a given history.')
 s=change(s,'ip = 80.0 * (1.0 - d_atp) * (s_na / (s_na + 0.35)) - 205.0 * d_atp','''ip = 80.0 * (1.0 - d_atp) * (s_na / (s_na + 0.35)) - 205.0 * d_atp
        if t>=21600:
            cond=prm['control']
            if cond=='suelo':
                ip=80.0*(1.0-d_floor)*(s_na/(s_na+0.35))-205.0*d_floor
            elif cond=='media205':
                ip=80.0*(1.0-d_atp)*(s_na/(s_na+0.35))-205.0*d_atp.mean(dim=1,keepdim=True)
            elif cond=='mediaI':
                excess=(d_atp-d_floor)*(205.0+80.0*s_na/(s_na+0.35))
                ip=ip+excess-excess.mean(dim=1,keepdim=True)
            elif cond=='plano':
                ip=ip.mean(dim=1,keepdim=True)
            elif cond=='fijo20':
                ip=ip+20.0
            elif cond=='fijo40':
                ip=ip+40.0
            elif cond=='fijo60':
                ip=ip+60.0
            elif cond=='sin_s':
                ip=-205.0*d_floor
            elif cond=='mediaS':
                ip=80.0*(1.0-d_floor)*(s_na/(s_na+0.35)).mean(dim=1,keepdim=True)-205.0*d_floor
            elif cond.startswith('parcial'):
                ip=ip+float(cond.removeprefix('parcial'))*.01*(d_atp-d_floor)*(205.0+80.0*s_na/(s_na+0.35))
            else:
                assert cond=='original'
            if t==21600:
                prm['actual']=ip.mean(dim=1).numpy().copy()''')
 # Direct event counts, no rate denominators or tie offsets. Only unexposed cells.
 s=change(s,'f=torch.bmm(net["priv_masks"],k[0]/dt_s)/19.0','f=torch.bmm(net["priv_masks"],k[0])')
 return s
def init():
 original=hist.code
 hist.code=lambda:code(original)
 try:g=hist.init()
 finally:hist.code=original
 return g
def design(net,task,part):
 n=net['B']
 read=np.zeros((n,8,400),np.float32)
 a=np.zeros((n,400,2),np.float32);b=np.zeros_like(a);c=np.zeros_like(a)
 truth=np.zeros((n,2),int);perm=np.zeros((n,8),int)
 N=4 if task in ('cuatro','cuatro8')else 2
 assert (N==4 and part in (0,1))or(N==2 and part==0)
 assert task in ('normal','segunda','cuatro','cuatro8','mitad','sin','blanco')
 for k,seed in enumerate(net['seeds']):
  rng=np.random.default_rng(seed+713793)
  p=rng.permutation(8);perm[k]=p
  idx=np.random.default_rng(seed).permutation(400)
  outside=rng.permutation(idx[320:])
  assert not net['patterns'][k,:,outside].any()
  cells=[]
  for j,x in enumerate(p):
   pool=rng.permutation(idx[35*x:35*(x+1)])
   assert net['patterns'][k,x,pool].sum()==35
   cells.append(pool)
   read[k,j,pool[24:]]=1.
  labels=np.random.default_rng(seed+1000737).permutation(N)
  for h,old in enumerate(labels[part*2:part*2+2]):
   truth[k,h]=old
   if task=='segunda':
    a[k,cells[6][:16],h]=1.;b[k,cells[old][:16],h]=1.
   else:
    L=8 if task=='mitad'else 16
    if task!='sin':a[k,cells[old][:L],h]=1.
    if task=='mitad':a[k,outside[15:23],h]=1.
    for j in (4,5):b[k,cells[j][:8],h]=1.
   if task!='sin':a[k,outside[:4],h]=1.
   b[k,outside[4:8],h]=1.
   length=4 if task=='cuatro'else 8
   for j in range(N):c[k,cells[j][16:(16+length)],h]=1.
   c[k,outside[8:12],h]=1.
 if task=='blanco':c.fill(0.)
 assert np.all(a.sum(1)==(0 if task=='sin'else 20))and np.all(b.sum(1)==20)
 assert np.all(c.sum(1)==(36 if task=='cuatro8'else 0 if task=='blanco'else 20))
 assert np.all(c[:,:,0]==c[:,:,1])and np.all(read.sum(2)==11)
 if task=='segunda':assert np.array_equal(a[:,:,0],a[:,:,1])
 else:assert np.array_equal(b[:,:,0],b[:,:,1])
 assert np.all((a+b+c)<=1.)and not np.any(read*(a+b+c).sum(2)[:,None,:])
 net['priv_masks']=torch.from_numpy(read)
 for k,t in zip(['primer_par','segundo_par','tercer_par'],[a,b,c],strict=True):net[k]=torch.from_numpy(t)
 return net,truth,perm,N
def settings(k):
 if k in ('control','original'):return 'original','nada'
 if k in ('copia','copiaSuelo','permutaS','permutaD','permutaS0','permutaD0','copiaS','copiaD'):
  return ('original' if k=='copia'or k.endswith('0')else'suelo'),k
 if k=='permutaDmedia':return 'media205','permutaD'
 return k,'nada'
def mutate(v,op):
 if op=='nada':return
 if op.startswith('copia'):
  if op in ('copia','copiaSuelo'):ids=range(len(STATES))
  else:ids=[STATES.index('s_na'if op=='copiaS'else'd_atp')]
  for i in ids:v[i][:,:,1]=v[i][:,:,0]
 elif op.startswith('permuta'):
  i=STATES.index('s_na'if 'S'in op else'd_atp')
  v[i]=v[i].flip([2])
 else:raise ValueError(op)

def one(g,n,ci,params,task,key,seed,part,tag):
 n,ix,perm,N=design(n,task,part)
 caching={'cuatro8':'cuatro','blanco':'normal'}
 spec=f'{key}-{task}-{tag}_{seed}_{ci}'
 cache=DEST/f'{key}-{caching.get(task,task)}_{seed}_{ci}.npz'
 fresh=tag=='original'and task not in caching
 condition,op=settings(tag)
 p=dict(params,quitar=False,copiar=[],control=condition)
 if not fresh:
  u=state(cache,n);mutate(u,op);p['entrada']=u
 a=g['simulate_paired_arm_chunk'](n,p,'sust',ci)['lectura']
 if fresh:
  assert not torch.equal(p['captura'][0][:,:,0],p['captura'][0][:,:,1])
  tmp=cache.with_suffix('.partial.npz')
  np.savez_compressed(tmp,semillas=n['seeds'],**{v:k.numpy()for v,k in zip(STATES+['rng'],p['captura'],strict=True)})
  tmp.replace(cache)
 rows=[]
 for win,lo,hi in spans(None)if fresh else spans(None)[-3:]:
  for j in (0,1):
   cells=a[win][0][:,:,j]
   assert np.array_equal(cells,np.rint(cells))and np.min(cells)>=0
   u=pd.DataFrame(cells.astype(int),columns=['n'+str(i)for i in range(8)])
   u['red']=n['seeds'];u['tarea']=task;u['grupo']=key;u['condicion']=tag
   u['historia']=ix[:,j];u['etiqueta']=perm[np.arange(len(ix)),ix[:,j]]
   u['opciones']=N;u['serie']=j+part*2;u['ruido']=ci;u['ventana']=win;u['inicio_ms']=lo/8.;u['fin_ms']=hi/8.
   u['ip_entrada']=p['actual'][:,j]
   u['sst_hz']=a[win][1][:,j];u['deplecion']=a[win][5][:,j]
   rows.append(u)
 ans=pd.concat(rows,ignore_index=True)
 assert np.isfinite(ans.select_dtypes('number').values).all()
 if tag in ('control','permutaD'):
  ref='original' if tag=='control'else'suelo'
  original=pd.read_parquet(DEST/f'{key}-{task}-{ref}_{seed}_{ci}.parquet')
  fields=['red','serie','ventana']
  b=ans.set_index(fields)
  a=original.set_index(fields).loc[b.index]
  use=[f'n{j}'for j in range(8)]+['historia','etiqueta','ip_entrada','sst_hz']
  pd.testing.assert_frame_equal(a[use],b[use],check_exact=True)
  print('Control correcto',tag,len(a),flush=True)
 f=DEST/(spec+'.parquet');tmp=f.with_suffix('.tmp');ans.to_parquet(tmp,index=False);tmp.replace(f)
def main(codes):
 g=init();p,_=config()
 DEST.mkdir(exist_ok=True,parents=True);net={}
 for m in codes:
  seed,key,task,tags=m.split('-');seed=int(seed)
  assert seed in (82000,83000,84000,85000)
  if seed not in net:net[seed]=g['build_architectures'](list(range(seed,seed+64)))
  for tag in tags.split(','):
   for part in range(2 if task in ('cuatro','cuatro8')else 1):
    for j in (0,1):
     ci=80+(seed-82000)//100+2*part+j
     dest=DEST/f'{key}-{task}-{tag}_{seed}_{ci}.parquet'
     if dest.exists():
      assert len(pd.read_parquet(dest)) in (576,192)
      continue
     now=time.monotonic();print('Inicio',dest.name,flush=True)
     n=g['slice_arch'](net[seed],j*32,j*32+32)
     one(g,n,ci,p[key],task,key,seed,part,tag)
     print('Hecho',dest.name,round(time.monotonic()-now,1),'s',flush=True)
if __name__=='__main__':main(sys.argv[1:])
