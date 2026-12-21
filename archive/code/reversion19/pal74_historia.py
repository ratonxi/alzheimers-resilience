"""Repeated and rearranged word pairs. Participant and word keys stay inside the local computation."""
from pal74_evaluar import *
def dataset(raw,title):
 return [z for z in raw if z['key']==title]
def subsets(w):
 sessions=defaultdict(list)
 for z in w:sessions[z['person'],z['session']].append(z)
 return {k:sorted(v,key=lambda z:z['a'][0])for k,v in sorted(sessions.items())}
@lru_cache(maxsize=1)
def session_labels():
 links={};objects=files('ds005059');sessions=sorted(sid(q)for q in objects)
 for q in objects:
  a={val(z['session'])for z in rows(q)}
  assert a=={int(sid(q)[1][4:])}
  links[sessions.index(sid(q))]=a.pop()
 return links
def describe(t):
 raw=dataset(t,'ds005059');ss=subsets(raw);links=session_labels()
 order0={p:sorted([s for u,s in ss if u==p],key=lambda s:links[s])for p,_ in ss}
 assert all(sorted(v)==v for v in order0.values())
 return ss,links,order0
def check(t):
 ss,links,order0=describe(t)
 ctrl=[];det=[];repet=[];allsets=Counter()
 for who,ordx in order0.items():
  packs={}
  for k in ordx:
   w=ss[who,k]
   content=tuple(tuple(z['pairs'])for z in w)
   allsets[content]+=1
   packs[k]={tuple(z['pairs']):z for z in w}
   assert len(packs[k])==len(w)
  for a,b in itertools.combinations(ordx,2):
   x=packs[a];y=packs[b]
   both=set(x)&set(y)
   def units(v):return {frozenset(q)for z in v for q in z}
   def words(v):return set().union(*units(v))
   def cues(v):return {c for z in v.values()for c in z['words']}
   def order(v):return tuple(tuple(z['idx'])for z in v.values())
   def r(v):return tuple(tuple(choices(z,'anotada'))for z in v.values())
   def times(v):
    a=np.concatenate([np.r_[z['a'],z['b']]for z in v.values()]);return np.diff(a)
   ctrl.append(dict(siguiente=ordx.index(b)==ordx.index(a)+1,distancia=links[b]-links[a],listas=len(both),misma_tarea=tuple(x)==tuple(y),
      listas_antes=len(x),listas_despues=len(y),parejas=len(units(x)&units(y)),palabras=len(words(x)&words(y)),pistas=len(cues(x)&cues(y)),
      mismos_tiempos=np.array_equal(times(x),times(y)),mismas_respuestas=r(x)==r(y),mismo_orden=order(x)==order(y)))
   for j in both:
    u,v=x[j],y[j]
    samea=np.array_equal(np.round(np.diff(u['a']),3),np.round(np.diff(v['a']),3))
    sameb=np.array_equal(np.round(np.diff(u['b']),3),np.round(np.diff(v['b']),3))
    ident=np.array_equal(u['idx'],v['idx'])
    (a0,a1)=[np.argsort(l['idx'])for l in (u,v)]
    a=np.array(choices(u,'anotada'))[a0]
    b=np.array(choices(v,'anotada'))[a1]
    det.append(dict(mismo_indice=u['number']==v['number'],orden=ident,misma_pregunta=u['words']==v['words'],voces=np.array_equal(a,b),
       solo_orden_valido=ident and u['words']!=v['words'],intervalos_iguales=samea and sameb,lado_igual=(u['dirs'][a0]==v['dirs'][a1]).sum(),respuestas_iguales=(a==b).sum()))
  contador=Counter(a for q in packs.values()for a in q)
  repet.append(dict(personas=1,con_varias=int(len(ordx)>1),con_alguna=int(max(contador.values())>=2),presencias=sum(n for n in contador.values()if n>=2),
    apariciones_mas=sum(n-1 for n in contador.values()),maximo=max(contador.values())))
 t0=pd.DataFrame(ctrl)
 x0=pd.DataFrame(det);y0=pd.DataFrame(repet)
 summary0=[]
 for name,w in [('todas',t0),('consecutivas',t0.loc[t0.siguiente]),('comparten_lista',t0.loc[t0.listas>0]),('mismo_estudio',t0.loc[t0.misma_tarea]),('sin_lista',t0.loc[t0.listas==0])]:
  c=w.sum().to_dict();c.pop('siguiente');c.pop('distancia')
  summary0.append(dict(grupo=name,comparaciones=len(w),**c))
 counts=y0.sum().to_dict();counts['maximo']=y0.maximo.max();counts.update(comparaciones=len(x0),**x0.sum().to_dict())
 return pd.DataFrame(summary0),pd.DataFrame([counts]),t0
def prepare(t,inverse=False,voice='anotada'):
 ss,links,order0=describe(t)
 result=[]
 for who,ordx in order0.items():
  prev={};past=set()
  for k in (ordx[::-1]if inverse else ordx):
   w=ss[who,k]
   W=set(u for z in w for q in z['pairs']for u in q)
   assert len(W)==12*len(w)
   new={}
   for z in w:
    arr=set(u for q in z['pairs']for u in q)
    repeated=tuple(z['pairs'])in past
    for j,(cue,tg,ans)in enumerate(zip(z['words'],z['targets'],choices(z,voice),strict=True)):
     d=dict(persona=who,sesion=k,lista=z['number'],posicion=z['idx'][j],pregunta=j,repite_lista=repeated,acierto=ans==tg,omision=ans=='',pista=cue,meta=tg,voz=ans,emision=bool(ans))
     if cue in prev:
      old=prev[cue]
      v=old[0]
      d.update(vieja=v,cambio=v!=tg,previa_correcta=old[1],era_pista=old[2],mismo_lado=old[3]==z['dirs'][j],
        distancia=abs(links[k]-links[old[4]]),anterior_lista=v in arr,anterior_sesion=v in W,antes_pos=old[5],antes_preg=old[6],
        anterior_segunda=old[7],anterior_lista_num=old[8],reaparece_meta=tg in prev,desfase=links[k]-links[old[4]])
     new[cue]=(tg,ans==tg,True,z['dirs'][j],k,z['idx'][j],j,z['dirs'][j],z['number'])
     new[tg]=(cue,ans==tg,False,1-z['dirs'][j],k,z['idx'][j],j,z['dirs'][j],z['number'])
     result.append(d)
    past.add(tuple(z['pairs']))
   prev.update(new)
 return pd.DataFrame(result)
def run():
 raw=parse(False)
 a,b,_=check(raw);print(a.to_string(index=False),flush=True);print(b.T.to_string(header=False),flush=True)
 x=prepare(raw);q=x.loc[x.cambio.notna()].copy();q['cambio']=q.cambio.astype(bool)
 v=q.groupby(['sesion','persona'])['cambio'].agg(['sum','size']);v['rep']=v['size']-v['sum']
 print('sesiones',len(v),'participantes',v.reset_index().persona.nunique(),'cambios',v['sum'].sum(),'no',v.rep.sum())
 print(v[['sum','rep']].gt(0).value_counts())
 print(q.groupby(['cambio','repite_lista','era_pista','anterior_lista','anterior_sesion']).size().to_string())
 print(q.groupby(['cambio','repite_lista','distancia']).size().to_string())
 for arr,k in [(a,'sesiones'),(b,'listas_iguales')]:write(arr,k)
if __name__=='__main__':run()
