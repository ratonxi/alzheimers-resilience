"""Timing diagnostics. Score actual changes of winner as well as shifts in activity."""
from r73_producto import events,eval0,oldstates,Path,np,pd,sys,stats0,layout
from r73_asociar_lectura import decide
def load(folder,seed,tag,mode):
 path=folder if mode=='base'else folder/'tiempo'/mode
 n=100+(seed-84000)//100
 fn=[path/f'{tag}_{seed}_{k}.parquet'for k in range(n,n+4)]
 if not all(q.is_file()for q in fn):return
 x=pd.concat([pd.read_parquet(q)for q in fn],ignore_index=True)
 assert not x.duplicated(['red','orden','mapa','ventana']).any()
 assert np.array_equal(x.objetivo,2+(x.consulta^x.mapa))
 assert np.array_equal(x.reciente,2+((1-x.orden)^x.mapa))
 assert np.array_equal(n+2*x.orden+(x.red-seed)//32,x.ruido)
 assert np.array_equal(layout(seed)[1][x.red-seed,x.orden,x.serie],x.mapa)
 return x
def run(folder,out):
 sides=[];numbers=[];delays=[];memory=[];checks=[];above=[]
 for seed in [84000,85000]:
  direct={}
  for mode in ('base','original','espera','juntas','reverso'):
   q=load(folder,seed,'base',mode)
   if q is None:continue
   if mode=='original':
    r=load(folder,seed,'base','base');r=r[r.ventana.str.startswith('lectura')].reset_index(drop=True)
    pd.testing.assert_frame_equal(r,q,check_exact=True)
    checks.append(dict(semilla=seed,redes=64,filas=len(r),valores=r.size))
    continue
   h=folder if mode=='base'else folder/'tiempo'/mode
   for zone,z in oldstates(h,seed).items():
    s=np.sign((z[...,1]-z[...,0])*(z[...,3]-z[...,2]))
    score,_=eval0(np.stack([s,-s],-1))
    memory.append(dict(semilla=seed,protocolo=mode,zona=zone,**stats0(score[['acierto','empates','dos','dos_mal','todas']])))
   for cond,d0,d1 in [('original','base','q1'),('suelo','fijar0','fijar1')]:
    a=load(folder,seed,d0,mode);b=load(folder,seed,d1,mode)
    if a is None or b is None:continue
    for win in ('lectura','lectura_breve','lectura_tarde'):
     x=pd.concat([a[a.ventana==win],b[b.ventana==win]],ignore_index=True)
     z,w=decide(x)
     u,v=events(a,win),events(b,win)
     D=np.stack([u[...,2]-u[...,3],v[...,2]-v[...,3]],-1)
     assert np.array_equal(events(a,win),u)
     k,n=eval0(D)
     for field,col in [('acierto','acierto'),('cambio_pregunta','combinacion'),('reciente','reciente'),('dos','dos'),('cambio_pareja','doble_clave_fija')]:
      assert np.array_equal(z[field],k[col])
     g=dict(semilla=seed,protocolo=mode,corriente=cond,ventana=win)
     z['parejas_respuesta_fija']=k.doble_respuesta_fija.to_numpy()
     z['pista_correcta']=(((np.sign(u[...,0]-u[...,1])+np.sign(v[...,1]-v[...,0]))+2)/4).mean((1,2))
     sides.append(dict(**g,**stats0(z)))
     numbers.append(dict(**g,**w))
     if win=='lectura_tarde':
      ix='original',seed
      if mode=='base':direct[cond]=z
      else:
       assert z.index.equals(direct[cond].index)
       delays.append(dict(**g,referencia='base',**stats0(z-direct[cond])))
      for alg,s in [('mayor',D),('menor',-D)]:
       score,_=eval0(s)
       above.append(dict(**g,criterio=alg,**stats0(score)))
 for name,rows in [('respuestas',sides),('cuentas',numbers),('comparacion',delays),('orden',memory),('control',checks),('signos',above)]:
  if rows:
   p=out/f'r73_tiempos_{name}.tsv';u=p.with_suffix('.nuevo.tsv');pd.DataFrame(rows).to_csv(u,sep='\t',index=False,lineterminator='\n');u.replace(p)
 if above:
  print(pd.DataFrame(above).query("criterio=='mayor'")[['semilla','protocolo','corriente','acierto','dos','dos_mal','reciente','doble_respuesta_fija']].round(5).to_string(index=False),flush=True)
 if memory:print(pd.DataFrame(memory).query("zona=='todas'")[['semilla','protocolo','acierto','dos','empates']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
