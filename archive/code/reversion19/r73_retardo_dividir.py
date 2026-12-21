"""Factorial counterfactual exchange of passive versus subsequent impulses of one state variable."""
import r73_retardo as b
from r73_retardo import a,torch,sys,STATES,Path,time,np,pd
from r73_pasivo import decay
CONDITIONS=('reconstruida','pasiva','nueva','suma')
def condition(n,seed,ci,delay,tag):
 start=a.state(b.path(seed,ci,0),n)
 state=a.state(b.path(seed,ci,delay),n)
 k=STATES.index('s_na')
 base=start[k].numpy()
 current=state[k].numpy()
 passive=decay(base,delay).astype(float)
 new=current.astype(float)-passive
 assert np.min(new)>=0 and np.array_equal((passive+new).astype('float32'),current)
 val=((passive if tag not in ('pasiva','suma')else passive[...,::-1])+(new if tag not in ('nueva','suma')else new[...,::-1])).astype('float32')
 assert np.allclose(val.sum(2,dtype=float),current.sum(2,dtype=float),rtol=1.e-7,atol=1.e-11)
 if tag=='reconstruida':assert np.array_equal(val,current)
 if tag=='suma':assert np.array_equal(val,current[...,::-1])
 state[k]=torch.from_numpy(val)
 return state
def task(g,n,ci,p0,seed,delay,tag):
 out=b.DEST/f'lectura{delay}-{tag}_{seed}_{ci}.parquet'
 assert delay in (600,1800,3600)and tag in CONDITIONS
 if out.exists():
  assert len(pd.read_parquet(out))==192;return
 n,ids,perms,options=a.design(n,'normal',0);t=b.N_0+8*delay
 u=condition(n,seed,ci,delay,tag)
 p=b.params(p0,u,'suelo',t,t+6800,True);v=b.call(g,n,p,ci)
 collected=[]
 for win,lo,hi in p['ventanas']:
  for j in (0,1):
   cells=v[win][0][:,:,j]
   assert np.array_equal(cells,np.rint(cells))and np.min(cells)>=0
   w=pd.DataFrame(cells.astype(int),columns=['n'+str(i)for i in range(8)])
   w['red']=n['seeds'];w['ruido']=ci;w['opciones']=options;w['serie']=j
   w['historia']=ids[:,j];w['etiqueta']=perms[np.arange(len(ids)),ids[:,j]]
   w['adicional_ms']=delay;w['condicion']=tag
   w['ventana']=win;w['inicio_ms']=lo/8.;w['fin_ms']=hi/8.
   w['ip_entrada']=p['actual'][:,j];w['sst_hz']=v[win][1][:,j];w['deplecion']=v[win][5][:,j]
   collected.append(w)
 ans=pd.concat(collected,ignore_index=True)
 assert np.isfinite(ans.select_dtypes('number').values).all()
 if tag=='reconstruida':
  ref=pd.read_parquet(b.DEST/f'lectura{delay}-suelo_{seed}_{ci}.parquet')
  pd.testing.assert_frame_equal(ans.drop(columns='condicion'),ref.drop(columns='condicion'),check_exact=True)
  print('Idéntica',delay,seed,ci,len(ans)*(len(ans.columns)-1),flush=True)
 tmp=out.with_suffix('.tmp');ans.to_parquet(tmp,index=False);tmp.replace(out)
def main(args):
 seed=int(args[0]);assert seed in (82000,83000)
 g=b.init();p=a.config()[0]['cambio']
 net=g['build_architectures'](list(range(seed,seed+64)))
 for delay in list(map(int,args[1:])):
  for tag in CONDITIONS:
   for j in (0,1):
    ci=80+(seed-82000)//100+j
    n=g['slice_arch'](net,j*32,j*32+32);clock=time.monotonic()
    print('Inicio',delay,tag,seed,ci,flush=True)
    task(g,n,ci,p,seed,delay,tag)
    print('OK',delay,tag,seed,ci,round(time.monotonic()-clock,1),'s',flush=True)
if __name__=='__main__':main(sys.argv[1:])
