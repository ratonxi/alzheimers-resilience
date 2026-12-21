from r6_simula import *
from pathlib import Path
TRIALS=[16,12,10,8,0]
def stimulus(net):
 pats=net['patterns'].cpu().numpy()
 B,M,N=pats.shape;assert (B,M,N)==(16,8,400)
 cues=np.zeros((len(TRIALS),B,N),np.float32);mask=np.zeros_like(pats)
 k0=[];k1=[]
 for ix,seed in enumerate(net['seeds']):
  rng=np.random.default_rng(37400+seed)
  # Los 35 primeros índices privados de cada patrón se recuperan de la permutación original.
  perm=np.random.default_rng(seed).permutation(N)
  direct=[]
  for j in range(8):
   a=rng.permutation(perm[35*j:35*(j+1)])
   assert pats[ix,j,a].sum()==35 and pats[ix,:,a].sum()==35
   direct.append(a[:16]);mask[ix,j,a[16:]]=1
  noise=rng.choice(perm[320:],size=4,replace=False)
  target,second=rng.choice(8,2,replace=False)
  k0.append(int(target));k1.append(int(second))
  for i,t in enumerate(TRIALS):
   cues[i,ix,np.r_[direct[target][:t],direct[second][:(16-t)],noise]]=1.
   p=pats[ix]@cues[i,ix]
   assert p[target]==t and p[second]==16-t and p.sum()==16
 assert (mask.sum(-1)==19).all() and (cues.sum(-1)==20).all() and (mask.sum(1)[None,:,:]*cues).sum()==0
 return torch.tensor(cues),torch.tensor(mask),k0,k1
def newtrials(b):
 first=20285+16*b;id_noise=92011+b
 path=DIR/f'distinta_{first}_{id_noise}.parquet'
 if path.exists():return
 net=draw(first)
 cues,mask,k0,k1=stimulus(net)
 regimes=[('ref',args(0.,'ref'))]+[(k,args(.35,k)) for k in ['base','doble','triple']]+[('solo_sst',args(.35,'base')|dict(f_dormant=0.))]
 rows=[];tic=time.time()
 for lab,par in regimes:
  for i,t in enumerate(TRIALS):
   net['cue_partial']=cues[i]
   z,sst,atp=F['dyn'](net,par,'partial_cue',id_noise,DEV)
   q=net['patterns']*(1-cues[i][:,None,:])
   for name,start,end in [('r6',500,1200),('durante',300,800),('tras',800,1600),('inicial',800,1200),('tardia',1200,1600),('antes',0,300)]:
    hz=z[start:end].sum(0)/((end-start)*.0005)
    for readout,v in [('fija',mask),('todos',net['patterns']),('segun_la_pista',q)]:
     a=(v@hz.unsqueeze(-1)).squeeze(-1)/v.sum(2)
     h=pd.DataFrame(a.numpy(),columns=[f'm{j}' for j in range(8)])
     h=h.assign(semilla=net['seeds'],ruido=id_noise,objetivo=k0,alternativo=k1,regimen=lab,tiempo=name,lectura=readout,intensidad=t,fondo=hz.mean(1).numpy(),deplecion=atp[start:end].mean(0).numpy(),freq_sst=sst[start:end].sum(0).mean(1).numpy()/((end-start)*.0005))
     rows.append(h)
  print(first,lab,round(time.time()-tic,1),flush=True)
 x=pd.concat(rows,ignore_index=True)
 assert len(x)==16*5*5*6*3
 # Actividad no condicionada por la pista antes de que se presente el estímulo.
 for k in ['fija','todos']:
  a=x[(x.tiempo=='antes')&(x.lectura==k)]
  assert a.groupby(['semilla','regimen'])[[f'm{j}' for j in range(8)]+['fondo','freq_sst','deplecion']].nunique().to_numpy().max()==1
 tmp=path.with_suffix('.partial');x.to_parquet(tmp,index=False);tmp.replace(path)
if __name__=='__main__':
 for i in range(8):newtrials(i)
