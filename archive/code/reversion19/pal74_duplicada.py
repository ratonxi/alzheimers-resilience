"""Aggregate check of duplicate *event annotations* within the existing anonymized group only."""
from pal74_historia import *
K='ds005059'
def fingerprint(table):
 return digest(json.dumps([[v[k]for k in sorted(v)if k not in ('session','list')]for v in table],ensure_ascii=False,separators=(',',':')).encode())
@lru_cache(maxsize=1)
def duplicate():
 ans=[];dupli=[]
 for suf in ('_beh.tsv','_events.tsv'):
  q=files(K,suf);lookup={sid(f):f for f in q}
  ids=sorted(sid(t)for t in files(K))
  hist=defaultdict(list)
  for entry in q:
   t=rows(entry)
   hist[identifier(entry),fingerprint(t)].append(sid(entry))
  matches=[sorted(z)for z in hist.values()if len(z)>1];assert len(matches)==1 and len(matches[0])==2
  a,b=matches[0];assert a[0]==b[0]
  w,u=rows(lookup[a]),rows(lookup[b]);assert len(w)==len(u)
  differences={k:sum(t[k]!=v[k]for t,v in zip(w,u))for k in w[0]}
  assert not any(n for k,n in differences.items()if k not in ('list','session'))
  d0=Counter(z['trial_type']for z,x in zip(w,u)if z['list']!=x['list'])
  counts=[sum(n*(n-1)//2 for n in Counter(identifier(v)for v in q).values())]
  ans.append(dict(tipo=suf[1:-4],archivos=len(q),contrastes=counts[0],duplicadas=len(matches),filas=len(w),excepciones_lista=differences['list'],
     tipos_con_excepcion='|'.join(f'{k}={v}'for k,v in sorted(d0.items())),preguntas_total=sum(t['trial_type']in ('TEST_PROBE','PROBE_START')for t in w),
     muestras=differences.get('sample'),inicios=differences['onset'],pistas=differences['probe_word'],respuestas=differences['resp_word']))
  dupli.append((ids.index(a),ids.index(b)))
 assert dupli[0]==dupli[1]
 return dupli[0],ans
def filter0(raw,mode='unica'):
 choice,_=duplicate()
 remove={'unica':choice[1:],'sin_dos':choice,'todas':(),'segunda':choice[:1]}[mode]
 return [z for z in raw if z['key']!=K or z['session']not in remove]
def compare(raw):
 result=[]
 for group in ('unica','segunda','sin_dos','todas'):
  w=filter0(raw,group);t=dataset(w,K)
  results=[]
  for z in t:
   h=choices(z,'anotada')
   m=(np.array(h)[:,None]==np.array(z['targets'])[None,:]).astype(int)
   v=grade(m)
   results.append(dict(p=z['person'],s=z['session'],aciertos=np.trace(m),primera=m[0,0],dos=v['dos'][MATCH].sum(),
     puntos=v['puntos'][MATCH].sum(),intercambios=v['dos_invertidas'][MATCH].sum(),omisiones=h.count(''),vocales=6-h.count('')))
  q=pd.DataFrame(results);v=q.groupby('p')
  for col in ('puntos','aciertos','dos','intercambios','primera','omisiones','vocales'):
   count=1 if col=='primera'else 6
   result.append(dict(tratamiento=group,medida=col,listas=len(q),sesiones=q.s.nunique(),total=q[col].sum(),denominador=len(q)*count,
             **summary(v[col].mean()/count,.5 if col=='puntos'else None)))
 return pd.DataFrame(result)
def run():
 _,info=duplicate()
 print(pd.DataFrame(info).to_string(index=False),flush=True)
 x=compare(parse(False));print(x.query("tratamiento!='segunda' and medida in ('dos','puntos','aciertos')")[['tratamiento','medida','listas','sesiones','personas','total','denominador','media','li','ls']].round(6).to_string(index=False))
 write(info,'duplicada');write(x,'sin_repetir')
if __name__=='__main__':run()
