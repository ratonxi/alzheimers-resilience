"""Time course of a synthetic state decoder. Compare the same architectures in each interval."""
from r73_nuevas_lectura import metrics,boot,stats0,Path,np,pd,sys
from scipy import stats
def layout(seed):
 rr=[];labels=[]
 for k in range(seed,seed+64):
  r=np.random.default_rng(k+713793)
  p=r.permutation(8);ix=np.random.default_rng(k).permutation(400)
  r.permutation(ix[320:])
  cells=np.stack([r.permutation(ix[35*x:35*(x+1)])for x in p])
  rr.append(cells[:2]);labels.append(np.random.default_rng(k+1000737).permutation(2))
 return np.stack(rr),np.stack(labels)
def tags(seed):return np.arange(2)+80+(seed-82000)//100
COLUMNS=['s_na','d_atp','w_e','ggirk','gsst','u_ee','x_ee','Vs']
def prior(folder,seed,delay):
 f=[folder/('retardo/antes'+str(delay)if delay else'nuevas/cambio-normal')for k in range(2)]
 fn=[q.with_name(f'{q.name}_{seed}_{k}.npz')for q,k in zip(f,tags(seed),strict=True)]
 if not all(x.is_file()for x in fn):return {},None
 states={};time=[]
 for p in fn:
  with np.load(p,allow_pickle=False)as data:
   for k in ['semillas']+COLUMNS+(['recuento','labels']if delay else[]):states.setdefault(k,[]).append(data[k])
   if delay:time.append(int(data['ventana']))
 a={k:np.concatenate(v)for k,v in states.items()}
 assert np.array_equal(a['semillas'],np.arange(seed,seed+64))
 idx,truth=layout(seed)
 result={}
 s=a['s_na'].astype(float);d=a['d_atp'].astype(float)
 a['ip']=80*(1-d)*s/(s+.35)-205*d;a['saturada']=s/(s+.35)
 def eval0(A):
  # A dimensions architecture, candidate, series. Same true candidate across controls.
  old=A[np.arange(64)[:,None],truth,np.arange(2)]
  alt=A[np.arange(64)[:,None],1-truth,np.arange(2)]
  diff=old-alt
  return pd.DataFrame(dict(antiguo=old.mean(1),otro=alt.mean(1),cambio=diff.mean(1),
      acierto_positivo=(np.sign(diff).mean(1)+1.)*.5,contraste=(np.sign(diff.mean(1))+1.)*.5,
      empate=(diff==0).mean(1),dos=(diff>0).all(1).astype(float),sesgo=abs(A[:,0].mean(1)-A[:,1].mean(1))),index=a['semillas'])
 activity=None
 if delay:
  assert np.array_equal(a['labels'],truth)and len(set(time))==1
  act=a['recuento'][:,:2].astype(float)
  U=eval0(act/(.011*time[0]));U['ninguna_2']=np.sum(act,axis=(1,2))==0
  U['ninguna']=(act.sum(1)==0).mean(1);activity=U
 for name in COLUMNS+['ip','saturada']:
  for label,col in [('inicio',slice(16)),('pista',slice(16,24)),('lectura',slice(24,None)),('todas',slice(None))]:
   f=a[name][np.arange(64)[:,None,None],idx[:,:,col]].astype(float).mean(2)
   result[label,name]=eval0(f)
 return result,activity
def data(folder,seed,delay,cond):
 ref=[folder/('retardo/lectura'+str(delay)+'-'+cond if delay else'nuevas/cambio-normal-'+cond)for k in range(2)]
 files=[q.with_name(f'{q.name}_{seed}_{k}.parquet')for q,k in zip(ref,tags(seed),strict=True)]
 if not all(x.is_file()for x in files):return None
 z=pd.concat([pd.read_parquet(x)for x in files])
 y=z[z.ventana.isin(['lectura','lectura_breve','lectura_tarde'])].copy()
 assert len(y)==384 and y.condicion.eq(cond).all()and y.opciones.eq(2).all() and y.historia.isin([0,1]).all()
 assert np.array_equal(layout(seed)[1][y.red-seed,y.serie],y.historia)
 return y
def run(folder,out):
 conds=[];rows=[];other=[];awake=[];joint=[];results={};comparisons=[]
 for seed in [82000,83000]:
  for dt in [0,300,600,1200,1800,3600]:
   vals,sp=prior(folder,seed,dt)
   if not vals:continue
   tag0=dict(semilla=seed,adicional_ms=dt,desde_segunda_ms=dt+600)
   if sp is not None:awake.append(dict(**tag0,**stats0(sp.astype(float))))
   for (area,k),v in vals.items():
    rows.append(dict(**tag0,zona=area,variable=k,**stats0(v)))
   for cond in ['original','suelo','media205','copiaSuelo']:
    y=data(folder,seed,dt,cond)
    if y is None:continue
    for win,t in y.groupby('ventana'):
     r,h=metrics(t)
     info=dict(**tag0,control=cond,ventana=win)
     assert np.array_equal(r.index,np.arange(seed,seed+64))
     if sp is not None:
      mask=sp.ninguna_2
      h.update(redes_sin_dos=sum(mask),acierto_sin_dos=r.loc[mask,'acierto'].mean(),acierto_resto=r.loc[~mask,'acierto'].mean())
     conds.append(dict(**info,**stats0(r)))
     other.append(dict(**info,**h));results[seed,dt,cond,win]=r
     if win!='lectura_tarde':continue
     for (area,k),v in vals.items():
      def rho(x,y):
       return stats.spearmanr(x,y).statistic if np.std(x)>1.e-10 and np.std(y)>1.e-10 else np.nan
      joint.append(dict(**info,zona=area,variable=k,rho_diferencia=rho(v.cambio,r.supresion),rho_acierto=rho(v.cambio,r.acierto),
        senal_y_fallo=sum(v.dos.eq(1)&r.todas.eq(0)),senal_y_acierto=sum(v.dos.eq(1)&r.todas.eq(1))))
 for (seed,dt,cond,win),r in results.items():
  for tag,k in [('original',(seed,dt,'original',win)),('inmediato',(seed,0,cond,win))]:
   if k not in results or (seed,dt,cond,win)==k:continue
   ref=results[k]
   assert ref.index.equals(r.index)
   comparisons.append(dict(semilla=seed,adicional_ms=dt,control=cond,ventana=win,frente=tag,**stats0(r-ref)))
 for name,v in [('respuesta',conds),('estado',rows),('cuentas',other),('relacion',joint),('espera',awake),('comparacion',comparisons)]:
  if v:
   p=out/('r73_retardo_'+name+'.tsv');u=p.with_suffix('.nuevo.tsv');pd.DataFrame(v).to_csv(u,index=False,sep='\t',lineterminator='\n');u.replace(p)
 print(pd.DataFrame(rows).query("zona=='lectura'and variable=='s_na'")[['semilla','adicional_ms','antiguo','otro','acierto_positivo','contraste','dos']].round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(conds).query("ventana=='lectura_tarde'")[['semilla','adicional_ms','control','acierto','li_acierto','ls_acierto','supresion','tasa']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
