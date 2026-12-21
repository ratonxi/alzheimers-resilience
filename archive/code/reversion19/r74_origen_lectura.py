"""Origins of the delay-period term in a fixed network. Two responses per independent architecture."""
from r73_pasivo import tags,layout,read,data,samples,metrics,decay,take,score,Path,np,pd,sys,stats0
from r73_dividir_lectura import exact,h12
TIMES=(600,1800,3600)
TAGS=('original','soloS','resto','ambas')
def load(q,seed,d,g,base):
 fs=[q/'origen'/f'lectura{d}-{g}_{seed}_{k}.parquet'for k in tags(seed)]
 if not all(p.is_file() for p in fs):return None
 z=pd.concat([pd.read_parquet(x)for x in fs])
 assert z.condicion.eq(g).all() and len(z)==384 and z.opciones.eq(2).all() and z.adicional_ms.eq(d).all()
 assert not z.duplicated(['red','serie','ventana']).any()
 assert np.array_equal(layout(seed)[1][z.red-seed,z.serie],z.historia)
 states=[];ns=0
 for ci in tags(seed):
  f=q/'origen'/f'antes{d}-{g}_{seed}_{ci}.npz'
  b=q/'retardo'/f'antes{d}_{seed}_{ci}.npz'
  with np.load(f,allow_pickle=False)as v,np.load(b,allow_pickle=False)as w:
   for key in ('semillas','rng','labels'):assert np.array_equal(v[key],w[key])
   if g=='original':
    for k in ('s_na','w_e','Vd','Vs','d_atp','x_ee','gsst','u_ee','x_es','ggirk'):
     assert np.array_equal(v[k],w[k]);ns+=v[k].size
   assert int(v['base'])==base and int(v['base'])+int(v['ventana'])==d
   states.append(v['s_na'])
 return z,np.concatenate(states),ns
def four(a,b,c,d):
 return [('soloS',.5*((b-a)+(d-c))),('resto',.5*((c-a)+(d-b))),('interaccion',d-b-c+a),
        ('soloS_unico',b-a),('resto_unico',c-a),('ambas',d-a),('diferencia',b-c)]
def run(q,out):
 checks=[];echo=[];eff=[];conf=[];counts=[];intr=[]
 cols=['acierto','empate','silencio','todas','sesgo','supresion','tasa']
 for seed in (82000,83000):
  ix,y=layout(seed);ix=ix[:,:,24:];assert ix.shape==(64,2,11)
  z0=take(read(q,seed,0)['s_na'],ix)
  for dt,base in zip(TIMES,(0,600,1800)):
   meta=dict(semilla=seed,adicional_ms=dt)
   ctrl=data(q,seed,dt,'suelo')
   z1=decay(z0,dt).astype(float)
   prepared={};guesses={}
   for tag in TAGS:
    if tag=='original'and dt!=600:
     a=read(q,seed,dt);d=ctrl;state=a['s_na']
    else:
     package=load(q,seed,dt,tag,base)
     if package is None:continue
     d,state,ns=package
     if tag=='original':
      tab=d.drop(columns='condicion')
      pd.testing.assert_frame_equal(tab,ctrl.drop(columns='condicion'),check_exact=True)
      checks.append(dict(**meta,celdas_lectura=tab.size,cotejo_estados=ns))
    m=take(state,ix).astype(float)
    passive=z1[...,::-1] if tag in ('soloS','ambas') else z1
    fresh=m-passive
    assert (fresh>=0.).all()
    old,alt=score(m,y);n,na=score(fresh,y);j,ja=score(passive,y)
    assert np.allclose(old-alt,n-na+j-ja)
    all_scores=(np.sign(old-alt)+1)*.5
    new_scores=(np.sign(n-na)+1)*.5
    for win,t in d.groupby('ventana'):
     p,ct=metrics(t)
     echo.append(dict(**meta,grupo=tag,ventana=win,**stats0(p[cols])))
     if win!='lectura_tarde':continue
     x=t.sort_values(['red','serie'])
     r=samples(x);assert np.array_equal(r.mean(1),p.acierto)
     guesses[tag]=r
     counts.append(dict(**meta,grupo=tag,**ct))
     extra=dict(estado=all_scores,nueva=new_scores,amplitud=old-alt,cambio=n-na,pasiva=j-ja,
          concuerda=(all_scores==r).astype(float),sin_impulso=((n+na)==0).astype(float),
          sesgo_0=(x.n0.to_numpy()<x.n1.to_numpy()).astype(float).reshape(64,2),
          preferencia_col_0=np.repeat(r[:,:1],2,axis=1),preferencia_col_1=np.repeat(r[:,1:],2,axis=1))
     w=pd.DataFrame({k:v.mean(1)for k,v in extra.items()},index=p.index)
     intr.append(dict(**meta,grupo=tag,**stats0(w)))
     prepared[tag]=pd.concat([p[cols],w[['estado','nueva','amplitud','cambio','pasiva']]],axis=1)
   if len(prepared)!=4:continue
   for name,t in four(*(prepared[k]for k in TAGS)):
    eff.append(dict(**meta,factor=name,**stats0(t),p=exact(t.acierto),p_estado=exact(t.estado),p_nueva=exact(t.nueva)))
   for tag,b in guesses.items():
    a=guesses['original']
    conf.append(dict(**meta,grupo=tag,acierto=a.mean(),tras=b.mean(),igual=(a==b).sum(),mejora=(b>a).sum(),
          baja=(b<a).sum(),invertidas=(abs(a-b)==1).sum(),empates=(b==.5).sum()))
 e=pd.DataFrame(eff)
 if len(e):
  ok=e.factor.isin(['soloS','resto'])
  assert ok.sum()<=12
  for k in ('p','p_estado','p_nueva'):
   e.loc[ok,'holm12_'+k]=h12(e.loc[ok,k])
 for key,x in [('control',checks),('estado',intr),('mediciones',echo),('efectos',e),('cambios',conf),('detalle',counts)]:
  if len(x):
   p=out/f'r74_origen_{key}.tsv';u=p.with_suffix('.nuevo.tsv');pd.DataFrame(x).to_csv(u,sep='\t',index=False,lineterminator='\n');u.replace(p)
 if len(e):print(e.query("factor in ['soloS','resto','interaccion']")[['semilla','adicional_ms','factor','acierto','li_acierto','ls_acierto','holm12_p','estado','nueva','cambio']].round(5).to_string(index=False),flush=True)
 if echo:print(pd.DataFrame(echo).query("ventana=='lectura_tarde'")[['semilla','adicional_ms','grupo','acierto','silencio','empate']].round(5).to_string(index=False))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
