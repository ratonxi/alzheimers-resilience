"""Voltage and spike counters over the entire formation. Reading without changing dynamics."""
import r74_coincidencia as old
import r74_enlace as ref
from r74_coincidencia import torch,sys,np,pd,Path,STATES,FunctionType,coords,ROOT,T0,change,time
NAMES=('spikes','Vd','Vs','ga','s_na')
OUT=ROOT/'senal'
def adapt(s,a,b):
 s=change(s,a,b)
 if a!='    registro={}' :return s
 s=change(s,'    for t in range(prm[\'desde\'],n_steps):','''    mask=prm['sombras']
    buffer=torch.zeros((B,N_E,5,2))
    registro_ms=torch.zeros((B,n_steps//8,12,5,2))
    seen=torch.zeros_like(Vd)
    seen0=torch.zeros_like(Vd)
    for t in range(prm['desde'],n_steps):
        if t==1200:prm['pre']=s_na.clone()
        if t%8==0:buffer.zero_()''')
 s=change(s,'            sf = spe.float()', '''            sf=spe.float()
            buffer[:,:,0]+=sf
            if t<1200:seen0+=sf
            else:seen+=sf''')
 s=change(s,'        s_na *= d_na','''        s_na *= d_na
        buffer[:,:,1]+=Vd
        buffer[:,:,2]+=Vs
        buffer[:,:,3]+=ga
        buffer[:,:,4]+=s_na
        if t%8==7:
            q=torch.bmm(mask,buffer.reshape(B,N_E,10))
            registro_ms[:,t//8]=q.reshape(B,12,5,2)''')
 s=change(s,'    registro={}', '''    prm['registro_ms']=registro_ms
    prm['contador']=seen
    prm['previa']=seen0
    prm['captura']=[v.clone()for v in ['''+', '.join(STATES)+''']]+[gen.get_state().clone()]
    registro={}''')
 return s

def initialize():
 return FunctionType(ref.init.__code__,dict(ref.init.__globals__,change=adapt))()
def prepare(net):
 mask=np.zeros((32,12,400),np.float32)
 for j,seed in enumerate(net['seeds']):
  cells,_,_,_=coords(seed)
  for zone,slice0 in enumerate([slice(0,16),slice(16,24),slice(24,35)]):
   for k in range(4):mask[j,zone*4+k,cells[k,slice0]]=1
 assert np.max(mask.sum(1))==1 and np.all(mask.sum(2)==np.repeat([16,8,11],4))
 assert np.array_equal(mask[:,8:],net['priv_masks'][:,:4].numpy())
 return torch.from_numpy(mask)
def one(g,n,seed,ci,part,trunc=None):
 cache=ROOT/f'antes_{seed}_{ci}.npz'
 n,labels,bits=old.design(n,part,0,'sinhint')
 with np.load(cache,allow_pickle=False)as v:
  assert np.array_equal(labels,v['labels'])and np.array_equal(bits,v['datos'])
 T=T0 if trunc is None else trunc
 p=dict(old.a.config()[0]['cambio'],ventanas=[('todo',0,T)],control='original',desde=0,hasta=T,sombras=prepare(n),actual=None)
 result=g['simulate_paired_arm_chunk'](n,p,'sust',ci)
 w=p['registro_ms'].numpy()
 assert w.shape==(32,T//8,12,5,2)and np.isfinite(w).all()
 if trunc is not None:return
 compare=old.a.state(cache,n)
 f=p['captura'];assert len(f)==len(compare)==25
 assert all(torch.equal(x,y)for x,y in zip(f,compare,strict=True))
 assert torch.equal((p['contador']+p['previa'])>0,p['captura'][STATES.index('s_na')]>0)
 # Match the exact passive recurrence even for a cell silent for the full stimulus and delay.
 before=p['pre'].numpy()
 prediction=before.copy()
 step=np.float32(np.exp(-.125/450))
 for _ in range(T-1200):np.multiply(prediction,step,out=prediction)
 now=p['captura'][STATES.index('s_na')].numpy()
 assert np.array_equal(prediction==now,p['contador'].numpy()==0) and np.all(now>=prediction)
 active0=p['previa'].numpy()>0;active=p['contador'].numpy()>0
 assert np.array_equal(active0,before>0)
 validate_trace(seed,ci,w,n,labels)
 out=OUT/f'senal_{seed}_{ci}.npz';tmp=out.with_suffix('.nuevo.npz')
 # Order saved as architecture, trajectory, role, group, channel, millisecond.
 x=w.reshape(32,T//8,3,4,5,2).transpose(0,5,2,3,4,1).copy()
 x[:,:,:,:,1:,:]/=np.array([16,8,11],np.float32)[None,None,:,None,None,None]*8
 assert np.all(x[:,:,:,:,0,:]==np.rint(x[:,:,:,:,0,:]))
 np.savez_compressed(tmp,datos=x,semillas=n['seeds'],labels=labels,canales=NAMES,
   pre=active0,despues=active,estados=np.array([v.numel()for v in f]))
 tmp.replace(out)
def validate_trace(seed,ci,w,n,labels):
 t=pd.read_parquet(ROOT/f'base_{seed}_{ci}.parquet')
 for win,start,stop in ref.SCHEDULE:
  x=t.loc[t.ventana.eq(win)].sort_values(['red','serie'])
  z=w[:,start//8:stop//8,:,0,:].sum(1).transpose(0,2,1).reshape(64,12)
  assert np.array_equal(x.mapa+2*x.fase,labels.ravel())
  u=x[['h'+str(k)for k in range(8)]].to_numpy().reshape(64,4,2).sum(-1)
  assert np.array_equal(z[:,:4],u)and np.array_equal(z[:,8:],x[['n'+str(k)for k in range(4)]].to_numpy())
def main(seed,options):
 assert seed in (88000,89000)
 g=initialize();net=g['build_architectures'](list(range(seed,seed+64)))
 OUT.mkdir(exist_ok=True)
 for ix in range(4):
  ci=140+(seed-88000)//100+ix
  if options and options[0]=='test':
   one(g,g['slice_arch'](net,0,32),seed,ci,0,1208);print('Contadores iniciados');return
  if options and ix not in map(int,options):continue
  if (OUT/f'senal_{seed}_{ci}.npz').is_file():continue
  j=ix%2;start=j*32;now=time.monotonic();print('Inicio',seed,ci,flush=True)
  one(g,g['slice_arch'](net,start,start+32),seed,ci,ix//2)
  print('Validado',seed,ci,round(time.monotonic()-now,1),'s',flush=True)
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2:])
