"""Follow the initial state through the waiting interval; intervene only at its start."""
import r73_retardo as b
from r73_retardo import a,torch,sys,STATES,Path,time,np,pd
F=b.DEST.parent/'origen'
TAGS=('soloS','resto','ambas')
DELAYS=[600,1800,3600]
def start(n,seed,ci,cond):
 data=a.state(b.path(seed,ci,0),n)
 for j,name in enumerate(STATES):
  t=data[j]
  assert t.ndim==3 and t.shape[2]==2
  if cond=='ambas'or(cond=='soloS'and name=='s_na')or(cond=='resto'and name!='s_na'):
   data[j]=t.flip([2])
 assert len(STATES)==24
 return data
def archive(seed,ci,tag,d):return F/f'antes{d}-{tag}_{seed}_{ci}.npz'
def advance(g,n,ci,p0,seed,base,d,tag):
 f=archive(seed,ci,tag,d)
 if f.exists():
  a.state(f,n);return
 n,ids,perms,options=a.design(n,'normal',0);assert options==2
 st,until=b.N_0+8*base,b.N_0+8*d
 init=a.state(archive(seed,ci,tag,base),n) if base else start(n,seed,ci,tag)
 p=b.params(p0,init,'original',st,until,False)
 r=b.call(g,n,p,ci)
 batch=p['captura'];old=a.state(b.path(seed,ci,d),n)
 assert all(torch.isfinite(v).all()for v in batch)and torch.equal(batch[-1],old[-1])
 if tag=='original':
  assert all(torch.equal(x,y)for x,y in zip(batch,old,strict=True))
  print('Recorrido previo reproducido',d,seed,ci,flush=True)
 tmp=f.with_suffix('.partial.npz')
 np.savez_compressed(tmp,semillas=n['seeds'],**{v:k.numpy() for v,k in zip(STATES+['rng'],batch,strict=True)},
    recuento=r['espera'][0],sst=r['espera'][1],prom_d=r['espera'][5],base=base,ventana=d-base,labels=ids)
 tmp.replace(f)
def probe(g,n,ci,p0,seed,tag,d):
 f=F/f'lectura{d}-{tag}_{seed}_{ci}.parquet'
 if f.exists():
  assert len(pd.read_parquet(f))==192;return
 n,ids,perm,N=a.design(n,'normal',0)
 t=b.N_0+8*d;u=a.state(archive(seed,ci,tag,d),n)
 p=b.params(p0,u,'suelo',t,t+6800,True);v=b.call(g,n,p,ci)
 collected=[]
 for win,lo,hi in p['ventanas']:
  for j in (0,1):
   cells=v[win][0][:,:,j]
   assert np.array_equal(cells,np.rint(cells)) and np.min(cells)>=0
   w=pd.DataFrame(cells.astype(int),columns=['n'+str(i)for i in range(8)])
   w['red']=n['seeds'];w['ruido']=ci;w['opciones']=N;w['serie']=j
   w['historia']=ids[:,j];w['etiqueta']=perm[np.arange(len(ids)),ids[:,j]]
   w['adicional_ms']=d;w['condicion']=tag
   w['ventana']=win;w['inicio_ms']=lo/8.;w['fin_ms']=hi/8.
   w['ip_entrada']=p['actual'][:,j];w['sst_hz']=v[win][1][:,j];w['deplecion']=v[win][5][:,j]
   collected.append(w)
 ans=pd.concat(collected,ignore_index=True);assert np.isfinite(ans.select_dtypes('number').values).all()
 if tag=='original':
  orig=pd.read_parquet(b.DEST/f'lectura{d}-suelo_{seed}_{ci}.parquet')
  pd.testing.assert_frame_equal(ans.drop(columns='condicion'),orig.drop(columns='condicion'),check_exact=True)
  print('Lectura reproducida',d,seed,ci,flush=True)
 tmp=f.with_suffix('.tmp');ans.to_parquet(tmp,index=False);tmp.replace(f)
def main(args):
 seed=int(args[0]);assert seed in (82000,83000)
 F.mkdir(exist_ok=True,parents=True)
 g=b.init();p=a.config()[0]['cambio']
 net=g['build_architectures'](list(range(seed,seed+64)))
 for code in args[1:]or ['control','todos']:
  assert code in ('control','todos')+TAGS
  for d in (DELAYS if code!='control'else DELAYS[:1]):
   for tag in (['original']if code=='control'else TAGS if code=='todos'else [code]):
    for j in (0,1):
     ci=80+(seed-82000)//100+j
     n=g['slice_arch'](net,j*32,j*32+32);clock=time.monotonic()
     print('Inicio',d,tag,seed,ci,flush=True)
     advance(g,n,ci,p,seed,([0]+DELAYS)[DELAYS.index(d)],d,tag)
     print('Espera',d,tag,seed,ci,round(time.monotonic()-clock,1),'s',flush=True)
     probe(g,n,ci,p,seed,tag,d)
     print('OK',d,tag,seed,ci,round(time.monotonic()-clock,1),'s',flush=True)
if __name__=='__main__':main(sys.argv[1:])
