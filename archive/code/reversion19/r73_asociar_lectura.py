"""Balanced association scores. A change of question in the same simulated future is a diagnostic only."""
from r73_nuevas_lectura import stats0,boot,Path,np,pd,sys
from scipy import stats
def checked(path,seed,tag):
 st=100+(seed-84000)//100
 fn=[path/f'{tag}_{seed}_{k}.parquet'for k in range(st,st+4)]
 if not all(p.is_file()for p in fn):return None
 a=pd.concat([pd.read_parquet(p)for p in fn],ignore_index=True)
 assert not a.duplicated(['red','orden','mapa','ventana']).any()
 assert np.array_equal(a.ruido,st+2*a.orden+((a.red-seed)//32))
 assert len(a)==(2304 if tag=='base'else 768)
 assert np.array_equal(a.objetivo,2+(a.mapa^a.consulta))and np.array_equal(a.reciente,2+((1-a.orden)^a.mapa))
 assert np.array_equal(np.arange(seed,seed+64),np.sort(a.red.unique()))
 assert a.groupby(['orden','ventana','red']).mapa.nunique().eq(2).all()
 keys=['n'+str(j)for j in range(8)]
 assert np.isfinite(a[keys].to_numpy(dtype=float)).all()and a[keys].to_numpy().min()>=0 and np.array_equal(a[keys].to_numpy(dtype=int),a[keys].to_numpy())
 labels=np.array([[np.random.default_rng(s+2002191+o*10000).permutation(2) for o in (0,1)]for s in range(seed,seed+64)])
 assert np.array_equal(labels[a.red-seed,a.orden,a.serie],a.mapa)
 return a
def decide(q):
 x=q.sort_values(['red','orden','mapa','consulta'])
 assert len(x)==512
 key=['red','orden','mapa']
 assert x.groupby(key).consulta.nunique().eq(2).all()
 for k in ['ruido','serie','reciente','modo','condicion','ip_entrada']:
  assert x.groupby(key)[k].nunique().eq(1).all(),k
 assert x.ventana.nunique()==1
 scale=(x.fin_ms.iloc[0]-x.inicio_ms.iloc[0])*.011
 raw=x[['n2','n3']].to_numpy().astype(int).reshape(64,2,2,2,2)
 d=raw[:,:,:,:,0]-raw[:,:,:,:,1]
 target=x.objetivo.to_numpy().reshape(d.shape)
 recent=x.reciente.to_numpy().reshape(d.shape)
 assert np.array_equal(target[:,:,:,0],5-target[:,:,:,1])and np.array_equal(recent[:,:,:,0],recent[:,:,:,1])
 z=np.where(target==2,d,-d);late=np.where(recent==2,d,-d)
 win=z>0;tie=z==0;lose=z<0;blank=raw.sum(-1)==0
 grade=(np.sign(z)+1)*.5
 hi=(np.sign(late)+1)*.5
 both=win.all(-1);neither=lose.all(-1)
 swap=(z[:,:,:,0]+z[:,:,:,1])
 triple=swap.sum(-1)
 assert np.array_equal(triple,((d[:,:,0,0]-d[:,:,0,1])-(d[:,:,1,0]-d[:,:,1,1])))
 assert np.allclose(triple.mean(1)/4,z.mean((1,2,3)))
 avg=lambda m:m.reshape(64,-1).mean(1)
 left=target==recent
 wins_hi=avg(grade[left]);wins_lo=avg(grade[~left])
 hit=avg(grade)
 assert np.array_equal((wins_hi+wins_lo)*.5,hit)
 main=pd.DataFrame(dict(acierto=hit,inverso=1-hit,reciente=avg(hi),acierto_ultima=wins_hi,acierto_primera=wins_lo,
      gana=avg(win),empate=avg(tie),error=avg(lose),silencio=avg(blank),tasa=avg(raw)/scale,dif=avg(z)/scale,dif_reciente=avg(late)/scale,
      dos=avg(both),dos_inverso=avg(neither),cambia_ganador=avg(both|neither),dos_empate=avg(tie.all(-1)),
      cambio_pregunta=avg((np.sign(swap)+1)*.5),cambio_pareja=avg((np.sign(triple)+1)*.5),
      ambas_ordenes=(triple>0).all(1).astype(float),cuatro=both.all(axis=(1,2)).astype(float),
      todas=win.all(axis=(1,2,3)).astype(float),sesgo_lado=avg((np.sign(d)+1)*.5),diferencia_absoluta=avg(abs(d))/scale,
      pista=avg(x[['n0','n1']].to_numpy())/scale,otras=avg(x[['n4','n5','n6','n7']].to_numpy())/scale),index=np.sort(x.red.unique()))
 assert np.array_equal(main.cuatro,main.todas)
 if x.modo.iloc[0]=='sinclave':
  assert np.all(main.acierto==.5)and np.array_equal(raw[:,:,:,0],raw[:,:,:,1])
  assert np.all(main.cambio_pareja==.5)
 c=dict(ensayos=z.size,aciertos=win.sum(),errores=lose.sum(),empates=tie.sum(),silencios=blank.sum(),
       dos_preguntas=both.size,dos_bien=both.sum(),dos_mal=neither.sum(),misma_eleccion=((d[:,:,:,0]*d[:,:,:,1])>0).sum(),
       contrastes=triple.size,positivos=(triple>0).sum(),nulos=(triple==0).sum(),negativos=(triple<0).sum(),
       redes_sobre_azar=(hit>.5).sum(),redes_bajo_azar=(hit<.5).sum(),redes_azar=(hit==.5).sum())
 return main,c
def transition(q):
 x=q.sort_values(['red','orden','mapa'])
 n=len(x);assert n==256 and x.ventana.nunique()==1
 win=x.ventana.iloc[0]
 seq=np.column_stack([x.orden,2+(x.orden^x.mapa),1-x.orden,x.reciente])
 group={'primera':0,'respuesta1':1,'segunda':2,'respuesta2':3,'espera1':3,'espera2':3}[win]
 cur=seq[:,group]
 raw=x[['n'+str(i)for i in range(8)]].to_numpy()
 entered=raw[np.arange(n),cur]
 opposite=raw[np.arange(n),cur^1]
 ref=np.zeros_like(entered)if group==0 else raw[np.arange(n),seq[:,group-1]]
 better=entered>opposite
 wins=(entered==raw.max(1))&((raw==entered[:,None]).sum(1)==1)
 scale=(x.fin_ms.iloc[0]-x.inicio_ms.iloc[0])*.011
 avg=lambda v:v.reshape(64,4).mean(1)
 return pd.DataFrame(dict(actual=avg(entered)/scale,alternativa=avg(opposite)/scale,anterior=avg(ref)/scale,
        supera=avg(better),empate=avg(entered==opposite),unica=avg(wins),silencio=avg(entered==0)))
def run(folder,out):
 r=[];counts=[];f=[];comparisons=[];cotejo=[]
 for seed in [84000,85000]:
  opt=[('asistida','original','base','q1'),('asistida','suelo','fijar0','fijar1'),('sola','original','sola0','sola1'),
    ('sola','suelo','suelosola0','suelosola1'),('neutra','suelo','neutra0','neutra1'),('asistida','copiaSuelo','copiada0','copiada1')]
  ok={}
  base=checked(folder,seed,'base')
  if base is None:continue
  q=base[~base.ventana.str.startswith('lectura')]
  assert len(q)==1536
  for k,x in q.groupby('ventana'):
   f.append(dict(semilla=seed,ventana=k,**stats0(transition(x))))
  first=base[base.ventana.str.startswith('lectura')].copy()
  ctrl=checked(folder,seed,'control')
  if ctrl is not None:
   ix=['red','orden','mapa','ventana']
   use=[u for u in first if u not in ix+['condicion']]
   pd.testing.assert_frame_equal(first.set_index(ix).sort_index()[use],ctrl.set_index(ix).sort_index()[use],check_exact=True)
   cotejo.append(dict(semilla=seed,redes=64,filas=len(ctrl),valores=len(ctrl)*len(use)))
  for name,change,a,b in opt:
   v=first if a=='base'else checked(folder,seed,a)
   w=checked(folder,seed,b)
   if v is None or w is None:continue
   assert v.consulta.eq(0).all()and w.consulta.eq(1).all()
   y=pd.concat([v,w],ignore_index=True)
   for label,x in y.groupby('ventana'):
    val,cnt=decide(x)
    tag=dict(semilla=seed,tarea=name,condicion=change,ventana=label,redes=64)
    r.append(dict(**tag,**stats0(val)));counts.append(dict(**tag,**cnt))
    ok[(name,change,label)]=val
  for (name,change,win),a in ok.items():
   for nn,cc in [(name,'original'),('asistida',change),('asistida','suelo')]:
    if (nn,cc,win)not in ok or(name,change)==(nn,cc):continue
    dest=nn+'_'+cc
    ref=ok[(nn,cc,win)]
    assert np.array_equal(ref.index,a.index)
    comparisons.append(dict(semilla=seed,tarea=name,condicion=change,ventana=win,frente=dest,**stats0(a-ref)))
 for k,rows in [('formacion',f),('respuesta',r),('cuentas',counts),('contrastes',comparisons),('cotejo',cotejo)]:
  if rows:
   p=out/f'r73_asociar_{k}.tsv';u=p.with_suffix('.nuevo.tsv')
   df=pd.DataFrame(rows).drop_duplicates()
   df.to_csv(u,index=False,sep='\t',lineterminator='\n');u.replace(p)
 if r:
  print(pd.DataFrame(r).query("ventana=='lectura_tarde'")[['semilla','tarea','condicion','acierto','li_acierto','ls_acierto','reciente','empate','dos','dos_inverso','cambio_pareja']].round(5).to_string(index=False),flush=True)
 if f:print(pd.DataFrame(f)[['semilla','ventana','actual','alternativa','anterior','supera','unica']].round(4).to_string(index=False))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
