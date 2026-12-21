"""Double recall relative to the true restricted schedule. No task strings in released tables."""
from pal74_evaluar import *
def timeline():
 d={};out=[]
 for key in VERS:
  cnt=Counter()
  for q in files(key):
   rec=rows(q);s=sid(q)
   probes=sorted([u for u in rec if u['trial_type']in ('TEST_PROBE','PROBE_START')],key=lambda z:float(z['onset']))
   times=np.array([float(w['onset'])for w in probes])
   allv=defaultdict(list)
   for e in sorted([a for a in rec if a['trial_type']=='REC_EVENT'and clean(a['resp_word'])],key=lambda a:float(a['onset'])):
    ti=float(e['onset']);k=np.searchsorted(times,ti,side='right')-1
    if k<0 or ti-times[k]>5.5:cnt['fuera_de_ventana']+=1;continue
    allv[k].append(clean(e['resp_word']));cnt['dentro_de_ventana']+=1
    el=probes[k]
    cnt['otra_lista']+=val(el['list'])!=val(e['list'])
    cnt['otra_posicion']+=val(el['probepos'])!=val(e['probepos'])
    cnt['otra_pista']+=clean(el['probe_word'])!=clean(e['probe_word'])
   for j,w in enumerate(probes):
    idx=key,s,val(w['list']),float(w['onset'])
    if idx in d:cnt['tiempo_duplicado']+=1
    d[idx]=allv[j]
  out.append(dict(conjunto=key,**cnt))
 return d,out
def schedule(raw):
 # predict queried study position from the chronological slot and the side alone, outside the held person
 data=defaultdict(lambda:np.zeros((2,6,6),int))
 for z in raw:
  for who in (z['person'],None):
   for j,k in enumerate(z['idx']):data[z['key'],who][z['dirs'][j],j,k]+=1
 def pred(z):
  k=z['key']
  count=(data[k,None]-data[k,z['person']])[z['dirs'],np.arange(6)]
  costs=count/np.maximum(count.sum(1,keepdims=True),1)
  orders=costs[np.arange(6),ORDERS].sum(1)
  best=ORDERS[np.flatnonzero(np.isclose(orders,orders.max(),rtol=0,atol=1.e-12))]
  return np.stack([np.eye(6,dtype=int)[np.argsort(z['idx'])[p]]for p in best])
 return pred
def duplicates(raw):
 d=[]
 for key in VERS:
  w=[z for z in raw if z['key']==key]
  for mode in ('palabra','pista','pareja','lista','lista_sin_orden'):
   groups=defaultdict(list)
   for z in w:
    units={'palabra':[x for p in z['pairs']for x in p],'pista':z['words'],'pareja':[tuple(sorted(p))for p in z['pairs']],
       'lista':[tuple(z['pairs'])],'lista_sin_orden':[tuple(sorted(x for p in z['pairs']for x in p))]}[mode]
    for v in units:groups[v].append((z['person'],z['session']))
   def quantify(k):
    vals=[Counter(v[:k]for v in g)for g in groups.values()]
    return sum(c for a in vals for c in a.values()if c>1)
   d.append(dict(conjunto=key,tipo=mode,apariciones=sum(map(len,groups.values())),unicas=len(groups),
     compartidas=sum(len(v)for v in groups.values()if len(set(p for p,s in v))>1),repetidas_persona=quantify(1),repetidas_sesion=quantify(2)))
 return d
def compute(mat):
 assert mat.shape==(6,6)and np.max(mat.sum(1))<=1
 it=I[MATCH];jt=J[MATCH]
 res=mat[np.arange(6),ORDERS]
 n=(res[:,it]*res[:,jt]).sum(1)
 ok=mat*(np.arange(6)[:,None]%2==np.arange(6)[None,:]%2)
 obs=(ok.diagonal()[it]*ok.diagonal()[jt]).sum()
 possible=(ok.sum(1)[it]*ok.sum(1)[jt]-(ok[it]*ok[jt]).sum(1)).sum()
 dist=[int(np.any(ok[k::2],axis=0).sum())for k in range(2)]
 maximum=sum(j*(j-1)//2 for j in dist)
 assert n.max()==maximum and n.sum()==6*possible and n[0]==obs
 return dict(pares=6,dos=obs,opciones=possible,maximo=maximum,nulo=possible/6,ventaja=obs-possible/6,completas=int(obs==6))
def run():
 raw=parse(False)
 lookup={k:sorted(sid(q)for q in files(k))for k in VERS}
 timeline0,control=timeline()
 pred=schedule(raw)
 z0=[];checks=defaultdict(Counter)
 for z in raw:
  key=z['key']
  tc=[timeline0[key,lookup[key][z['session']],z['number'],float(v['onset'])]for v in z['p']]
  a=choices(z,'anotada');p=choices(z,'primera');cl=[v[0]if v else''for v in tc]
  checks[key]['preguntas']+=6
  checks[key]['primera_no_coincide']+=sum(u!=v for u,v in zip(p,cl))
  checks[key]['anotada_no_aparece']+=sum(bool(u)and u not in v for u,v in zip(a,tc))
  for tag,rep in [('anotada',a),('primera',p),('reloj',cl)]:
   mat=(np.array(rep)[:,None]==np.array(z['targets'])[None,:]).astype(int)
   z0.append(dict(persona=z['person'],estudio=key,lectura=tag,**compute(mat),aciertos=np.trace(mat)))
  h=pred(z)
  z0.append(dict(persona=z['person'],estudio=key,lectura='lado',pares=6,dos=np.mean([grade(m)['dos'][MATCH].sum()for m in h]),
     puntos=np.mean([grade(m)['puntos'][MATCH].sum()for m in h]),aciertos=np.mean([np.trace(m)for m in h])))
 for e in control:e.update(checks[e['conjunto']])
 t=pd.DataFrame(z0)
 tabs=[]
 for name,w in splits(t):
  for tag,part in w.groupby('lectura'):
   aggregate=part.groupby('persona').sum(numeric_only=True)
   for k in (['dos','puntos','aciertos']if tag=='lado'else['aciertos','dos','nulo','ventaja','opciones','maximo','entre_posibles','sobre_maximo','lista_entera']):
    num,den=aggregate['pares'],aggregate['pares']
    if k=='entre_posibles':num,den=aggregate.dos,aggregate.opciones
    elif k=='sobre_maximo':num,den=aggregate.dos,aggregate.maximo
    elif k=='lista_entera':num,den=aggregate.completas,aggregate.pares/6
    else:num=aggregate[k]
    center=0 if k=='ventaja'else(.5 if k=='puntos'else None)
    tabs.append(dict(poblacion=name,lectura=tag,medida=k,numerador=num.sum(),denominador=den.sum(),**summary(num/den.replace(0,np.nan),center)))
 a=pd.DataFrame(tabs);b=pd.DataFrame(duplicates(raw))
 for name,obj in [('doble',a),('repetidas',b),('reloj_voz',control)]:write(obj,name)
 print(b.to_string(index=False),flush=True);print(control,flush=True)
 print(a.query("poblacion=='PAL1' and (lectura in ('anotada','lado') or medida in ('dos','ventaja'))")[['lectura','medida','numerador','denominador','personas','media','li','ls','superan']].round(5).to_string(index=False))
if __name__=='__main__':run()
