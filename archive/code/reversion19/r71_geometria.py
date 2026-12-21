"""Control de fatiga local. El lector original promedia sobre 19 células.
Conservar los conteos de la submuestra de 11 en la misma escala de conteo (tasa ficticia
por 19) durante el cálculo de fracciones. Reescalar las tasas por 19/11 para comunicarlas.
"""
from r71_historias import init,config,folder,STATES,make,spans
from pathlib import Path
import numpy as np,pandas as pd,sys,time
def design(net,small=False):
 n=make(net,False)
 import torch
 a,b,c=[n[q].numpy().copy()for q in ['primer_par','segundo_par','tercer_par']]
 cue=a.copy()
 read=n['priv_masks'].numpy().copy()
 final=c.copy()
 for j,seed in enumerate(n['seeds']):
  rng=np.random.default_rng(seed+778312);outside=np.random.default_rng(seed).permutation(400)[320:]
  if small:
   spare=outside[np.sum(a[j,outside,:]+b[j,outside,:]+c[j,outside,:],axis=1)==0]
   add=rng.choice(spare,8,replace=False)
  for tag in range(8):
   if not small:
    held=rng.choice(np.flatnonzero(read[j,tag]),8,replace=False)
    read[j,tag,held]=0.
   if tag not in [0,4]:continue
   h=0 if tag==0 else 1
   old=np.setdiff1d(np.flatnonzero(a[j,:,h]),outside)
   both=old[c[j,old,0]>0]
   other=old[c[j,old,0]==0]
   assert len(other)==len(both)==8 and (c[j,both,1]==1.).all()
   if small:
    cue[j,other,h]=0.;cue[j,add,h]=1.
    held=other
   final[j,both,:]=0.;final[j,held,:]=1.
  assert not np.any(final[j,:,:]*cue[j,:,:])
  assert not np.any(final[j,:,:]*b[j,:,:])
  assert (final[j,:,0]==final[j,:,1]).all()
 assert not np.any((cue+final+b+c).sum(2)[:,None,:]*read)
 assert np.all(read.sum(2)==(19 if small else 11))
 assert np.all(cue.sum(1)==20.)and np.all(c.sum(1)==20.)and np.all(final.sum(1)==20.)
 n['priv_masks']=torch.from_numpy(read)
 n['primer_par']=torch.from_numpy(cue)
 return n,torch.from_numpy(c),torch.from_numpy(final)
def state(cache,n):
 import torch
 with np.load(cache,allow_pickle=False)as data:
  assert np.array_equal(n['seeds'],data['semillas'])
  return [torch.from_numpy(data[k])for k in STATES+['rng']]
def run(g,n,param,stim,ci,cache,full,code,side,group):
 n['tercer_par']=stim
 p=dict(param,quitar=False,copiar=[])
 if not full:p['entrada']=state(cache,n)
 x=g['simulate_paired_arm_chunk'](n,p,'sust',ci)['lectura']
 if full:
  tmp=cache.with_suffix('.tmp.npz')
  np.savez_compressed(tmp,semillas=n['seeds'],**{v:k.numpy()for v,k in zip(STATES+['rng'],p['captura'],strict=True)})
  tmp.replace(cache)
 rows=[]
 for win,lo,hi in spans(None)if full else spans(None)[-3:]:
  for j,old in enumerate([0,4]):
   u=pd.DataFrame(x[win][0][:,:,j],columns=['e'+str(k)for k in range(8)])
   u['red']=n['seeds'];u['grupo']=group;u['modo']=code;u['copia']=side;u['historia']=old;u['ruido']=ci;u['ventana']=win;u['inicio_ms']=lo/8.;u['fin_ms']=hi/8.
   u['lectoras']=int(n['priv_masks'][0,0].sum())
   rows.append(u)
 return pd.concat(rows,ignore_index=True)
def main(seed,keys):
 g=init();p,_=config()
 root=folder/'historias';out=root/'geometria'
 out.mkdir(exist_ok=True,parents=True)
 assert seed in [80000,81000]
 net=g['build_architectures'](list(range(seed,seed+64)))
 for code0 in keys:
  key,mode=code0.split('-')
  assert mode in ('mitad','entera')
  small=mode=='mitad'
  for i in [0,1]:
   ci=i if seed==80000 else 40+i
   n,old,new=design(g['slice_arch'](net,i*32,(i+1)*32),small)
   cache=(out/f'{key}-mitad_{seed}_{ci}.npz' if small else root/'estados'/f'{key}-normal_{seed}_{ci}.npz')
   for kind,probe in [('repeticion',old),('distinta',new)]:
    path=out/f'{key}-{mode}-{kind}_{seed}_{ci}.parquet'
    full=small and kind=='repeticion'
    if path.exists():
     assert cache.exists() and len(pd.read_parquet(path))==(576 if full else 192)
     continue
    now=time.monotonic();print('Inicio',path.name,flush=True)
    t=run(g,n,p[key],probe,ci,cache,full,mode,kind,key)
    assert t.select_dtypes('number').notna().all().all()
    if not small and kind=='repeticion':
     orig=pd.read_parquet(root/f'{key}-normal-ninguna_{seed}_{ci}.parquet')
     ix=['red','historia','ventana'];e=['e'+str(i)for i in range(8)]
     q=orig.set_index(ix).loc[t.set_index(ix).index,e]
     assert np.all(t[e].to_numpy()<=q.to_numpy()+1.e-4)
    tmp=path.with_suffix('.tmp');t.to_parquet(tmp,index=False);tmp.replace(path)
    print('Hecho',path.name,round(time.monotonic()-now,1),'s',flush=True)
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2:])
