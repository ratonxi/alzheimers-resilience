"""Reconstruct order by appearance and clock rather than rely on labels. No export of words or subject codes."""
from pal74_fuentes import *
import numpy as np,pandas as pd,unicodedata,itertools
from collections import Counter,defaultdict
def write(rows,k):
 t=pd.DataFrame(rows)
 assert not any(j in t for j in ('user','sub','subject','id','key','ses','response','word','probe','who','resp_word','study_1','study_2','cue'))
 p=R/('pal74_'+k+'.tsv');u=p.with_suffix('.nuevo.tsv');t.to_csv(u,index=False,sep='\t',lineterminator='\n');u.replace(p)
def files(key,kind='_beh.tsv'):
 return [q for q in index(key)if q['key'].endswith(kind)]
def rows(q):
 with file(q).open(encoding='UTF8')as f:return list(csv.DictReader(f,delimiter='\t'))
def clean(t):
 x=unicodedata.normalize('NFC',str(t)).strip().upper()
 return ''if x in ('NA','N/A','PASS','<>','NAN','-999','-1','-','<VOC>','')or not any(a.isalpha()for a in x)else x
def val(t):
 try:return int(float(t))
 except (ValueError,TypeError):return -999
def order(key,q,source,person,session,counts):
 items=rows(q);events=Counter(a['trial_type']for a in items)
 study='STUDY_PAIR'
 probe='PROBE_START'if 'PROBE_START'in events else 'TEST_PROBE'
 assert not('TEST_PROBE'in events and 'PROBE_START'in events)
 block='inicio'if probe=='PROBE_START'else ('con_fin'if 'PROBE_OFF'in events else 'clasico')
 group=defaultdict(list)
 for row in items:group[val(row['list'])].append(row)
 for h,d in sorted(group.items()):
  s=sorted([u for u in d if u['trial_type']==study],key=lambda z:float(z['onset']))
  p=sorted([u for u in d if u['trial_type']==probe],key=lambda z:float(z['onset']))
  if not s and not p:continue
  counts['listas']+=1;counts['filas_estudio']+=len(s);counts['pistas']+=len(p)
  if h<1:counts['practica']+=1;counts['pistas_practica']+=len(p);continue
  if 'stim_list'in d[0]:
   v=set(val(z['stim_list'])for z in s+p)
   if v!={0} or any(a['trial_type']=='STIM_ON'or val(a.get('stimulation'))==1 for a in d):
    counts['con_estimulo_o_incierta']+=1;counts['pistas_con_estimulo']+=len(p);continue
  if len(s)!=6 or len(p)!=6:counts['incompleta']+=1;counts['pistas_incompleta']+=len(p);continue
  a=np.array([float(z['onset'])for z in s]);b=np.array([float(z['onset'])for z in p])
  if not (np.all(np.diff(a)>0)and np.all(np.diff(b)>0)and a[-1]<b[0]):counts['reloj']+=1;continue
  pairs=[tuple(clean(j[k])for k in ('study_1','study_2'))for j in s]
  members={v:(i,j)for i,u in enumerate(pairs)for j,v in enumerate(u)}
  if len(members)<12 or ''in members:counts['duplicados']+=1;continue
  words=[clean(j['probe_word'])for j in p]
  if not all(w in members for w in words):counts['pista_desconocida']+=1;continue
  idx=np.array([members[u][0]for u in words]);dirs=np.array([members[u][1]for u in words])
  if sorted(idx)!=list(range(6)):counts['doble_pista']+=1;continue
  recs=sorted([j for j in d if j['trial_type']=='REC_EVENT'],key=lambda z:float(z['onset']))
  rec=defaultdict(list)
  for z in recs:
   j=val(z['probepos'])-1
   if not(0<=j<6 and idx[j]+1==val(z['serialpos'])and clean(z['probe_word'])==words[j]):
    counts['rec_desajuste']+=1;continue
   if clean(z['resp_word']):rec[j].append(z)
  counts['validas']+=1;counts['filas_validas']+=len(p)
  counts['numero_rec']+=len(recs)
  counts['diferente_indice_estudio']+=sum(i+1!=val(v['serialpos'])for i,v in enumerate(s))
  counts['diferente_indice_pregunta']+=sum(j+1!=val(v['probepos'])for j,v in enumerate(p))
  counts['diferente_posicion']+=sum(idx[j]+1!=val(v['serialpos'])for j,v in enumerate(p))
  counts['diferente_contenido']+=sum(pairs[idx[j]]!=tuple(clean(v[k])for k in ('study_1','study_2')) for j,v in enumerate(p))
  counts['posiciones_no_alternas']+=sum(idx%2!=np.arange(6)%2)
  counts['preguntas_no_alternas']+=sum(dirs%2!=np.arange(6)%2)
  counts['estudio_anticipa']+=sum(clean(s[i]['resp_word'])==clean(z['resp_word']) and bool(clean(z['resp_word'])) for i,z in zip(idx,p))
  counts['vocales_anotadas']+=sum(bool(clean(z['resp_word']))for z in p)
  counts['varias_voces']+=sum(len(rec[j])>1 for j in range(6))
  counts['preguntas_con_voz']+=sum(bool(rec[j])for j in range(6))
  counts['pares_tarde']+=sum(float(z['onset'])-b[j]>5.2 for j in range(6)for z in rec[j])
  result=dict(key=key,source=source,mode=block,person=person,session=session,number=h,idx=idx,dirs=dirs,
        a=a,b=b,pairs=pairs,words=words,rec=rec,p=p,s=s,seq=tuple(members[k]for k in words),
        targets=[pairs[k][1-dir0]for k,dir0 in zip(idx,dirs)],numeric=sum(z['trial_type']=='PROB'and a[-1]<float(z['onset'])<b[0]for z in d))
  yield result
def identifier(q):return q['key'].split('/')[1]
def sid(q):
 t=q['key'].split('/')
 assert len(t)==5
 return tuple(t[1:3])
def parse(summary=True):
 result=[];audits=[];positions=[];cross=[];typ=[];seqs=[];keys={}
 for key in VERS:
  ids=sorted(set(sid(q)for q in files(key)))
  assert len(ids)==len(files(key))
  for src,tail in [('conducta','_beh.tsv'),('eventos','_events.tsv')]:
   counts=Counter();lists=[]
   items=files(key,tail)
   for q in items:
    person=identifier(q);sess=ids.index(sid(q))
    lists.extend(order(key,q,src,person,sess,counts))
   if summary:
    ids0=[z['person']for z in lists]
    audits.append(dict(coleccion=key,tipo=src,archivos=len(items),personas_totales=len(set(identifier(q)for q in items)),
             sesiones_validas=len(set(z['session']for z in lists)),personas_validas=len(set(ids0)),**counts))
   if src=='conducta':result+=lists;main=lists
   elif summary:
    def lookup(t):return {(z['person'],z['session'],z['number']):z for z in t}
    a,b=lookup(main),lookup(lists)
    known=a.keys()&b.keys()
    check=Counter()
    for k in known:
     u,v=a[k],b[k]
     for fld in ['pairs','words','targets','seq']:check[fld]+=u[fld]!=v[fld]
     check['respuestas']+=sum(clean(i['resp_word'])!=clean(j['resp_word'])for i,j in zip(u['p'],v['p']))
    cross.append(dict(coleccion=key,compartidas=len(known),solo_conducta=len(a)-len(known),solo_eventos=len(b)-len(known),**check))
  if not summary:continue
  keys[key]={q['person']for q in main}
  for mode in ['todos']+sorted(set(z['mode']for z in main)):
   t=[z for z in main if mode=='todos'or z['mode']==mode]
   tuples=Counter(tuple(z['idx']+1)for z in t)
   for tup,n in sorted(tuples.items()):seqs.append(dict(coleccion=key,formato=mode,orden=''.join(map(str,tup)),n=n))
   pos=np.stack([z['idx']for z in t]);dirs=np.stack([z['dirs']for z in t])
   for i in range(6):
    for j in range(6):
     z=dirs[:,j][pos[:,j]==i]
     positions.append(dict(coleccion=key,formato=mode,estudiada=i+1,preguntada=j+1,casos=len(z),pista_2=sum(z),pista_1=len(z)-sum(z)))
   typ.append(dict(coleccion=key,formato=mode,listas=len(t),personas=len(set(q['person']for q in t)),ordenes=len(tuples),
        minimo=min(tuples.values()),maximo=max(tuples.values()),pares_siempre=sum(np.all((pos%2)==(np.arange(6)%2),1)),
        pista1_tres=sum(dirs.sum(1)==3),sesion_con_cuentas=sum(q['numeric']>0 for q in t),
        intervalo_medio=np.mean([q['b'][0]-q['a'][-1]for q in t]),intervalo_min=np.min([q['b'][0]-q['a'][-1]for q in t])))
 if summary:
  audit=pd.DataFrame(audits).fillna(0)
  for x,k in [(audit,'calidad'),(cross,'contraste_archivos'),(positions,'paridad'),(typ,'orden'),(seqs,'secuencias')]:write(x,k)
  print(audit.T.to_string(),flush=True)
  print(pd.DataFrame(cross).to_string(index=False),flush=True);print(pd.DataFrame(typ).to_string(index=False),flush=True)
  print('Intersección',len(set.intersection(*keys.values())),flush=True)
 return result
if __name__=='__main__':parse()
