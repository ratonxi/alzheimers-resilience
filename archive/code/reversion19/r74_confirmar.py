"""Stop the integration exactly before the new query. No testing of labels at this stage."""
import r74_coincidencia as old
import r74_enlace as ref
from r74_coincidencia import torch,sys,np,pd,Path,STATES,FunctionType,coords,ROOT,T0,change,time
from r74_congelar import BATCH,path_weights
OUT=ROOT/'confirmacion'
def adapt(s,a,b):
 s=change(s,a,b)
 if a!='    registro={}' :return s
 return change(s,'    registro={}', '''    prm['captura']=[v.clone()for v in ['''+', '.join(STATES)+''']]+[gen.get_state().clone()]
    registro={}''')
def initialize():return FunctionType(ref.init.__code__,dict(ref.init.__globals__,change=adapt))()
def one(g,n,seed,ci,part):
 n,labels,bits=old.design(n,part,0,'sinhint')
 p=dict(old.a.config()[0]['cambio'],ventanas=[('todo',0,T0)],control='original',desde=0,hasta=T0,actual=None)
 g['simulate_paired_arm_chunk'](n,p,'sust',ci)
 f=p['captura']
 assert len(f)==25 and all(torch.isfinite(x).all()for x in f)
 if seed==88000:
  cache=ROOT/f'antes_{seed}_{ci}.npz'
  compare=old.a.state(cache,n)
  assert all(torch.equal(x,y)for x,y in zip(f,compare,strict=True))
  with np.load(cache,allow_pickle=False)as v:
   assert np.array_equal(labels,v['labels'])and np.array_equal(bits,v['datos'])
  (OUT/'control.tsv').write_text('semilla\tlote\tpasos\tvariables\testado_generador\tentradas\n'+
           f'{seed}\t{ci}\t{T0}\t{len(f)-1}\t1\t1\n',encoding='utf-8')
  return
 out=OUT/f'antes_{seed}_{ci}.npz';tmp=out.with_suffix('.nuevo.npz')
 assert not out.exists()
 np.savez_compressed(tmp,semillas=n['seeds'],labels=labels,datos=bits,**{v:k.numpy()for v,k in zip(STATES+['rng'],f,strict=True)})
 with np.load(tmp,allow_pickle=False)as v:
  for name,k in zip(STATES+['rng'],f,strict=True):assert np.array_equal(k.numpy(),v[name])
 tmp.replace(out)
def main(args):
 assert path_weights(ROOT).is_file()
 g=initialize()
 for key in args:
  seed=88000 if key=='control' else int(key)
  assert key=='control' or seed in BATCH
  net=g['build_architectures'](list(range(seed,seed+64)))
  for ix in range(1 if key=='control'else 4):
   ci=120+(seed-86000)//100+ix
   if (OUT/f'antes_{seed}_{ci}.npz').is_file():continue
   start=32*(ix%2);now=time.monotonic();print('Inicio',seed,ci,flush=True)
   one(g,g['slice_arch'](net,start,start+32),seed,ci,ix//2)
   print('Hecho',seed,ci,round(time.monotonic()-now,1),'s',flush=True)
if __name__=='__main__':main(sys.argv[1:])
