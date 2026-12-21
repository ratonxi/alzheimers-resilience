"""Cued verbal recall. The six target words at study are distinct, and response labels are outcomes."""
from pal74_orden import *
from scipy import stats
from functools import lru_cache
I,J=np.triu_indices(6,1)
MATCH=(I%2==J%2)
ORDERS=np.array([p for p in itertools.permutations(range(6))if all(j%2==w%2 for j,w in enumerate(p))])
assert len(ORDERS)==36 and MATCH.sum()==6
def train(raw):
 rates=defaultdict(Counter)
 for t in raw:
  for scale in ('all',t['mode']):
   rates[t['key'],scale,None].update([tuple(t['idx'])])
   rates[t['key'],scale,t['person']].update([tuple(t['idx'])])
 @lru_cache(None)
 def leave(key,block,who):
  dist=rates[key,block,None]-rates[key,block,who]
  counts=np.array([dist[tuple(p)]for p in ORDERS])
  if counts.sum()==0:return leave(key,'all',who)
  matrix=np.einsum('bij,b->ij',np.eye(6)[ORDERS],counts)
  return ORDERS[matrix[np.arange(6)[None,:],ORDERS].sum(1).argmax()],matrix
 return leave
def choices(z,tag):
 p=z['p'];r=z['rec']
 if tag=='anotada':return [clean(a['resp_word'])for a in p]
 if tag=='primera':return [clean(r[i][0]['resp_word'])if r[i]else''for i in range(6)]
 if tag=='ultima':return [clean(r[i][-1]['resp_word'])if r[i]else''for i in range(6)]
 raise KeyError(tag)
def grade(scores,i=I,j=J):
 a=scores[i,i];b=scores[j,j];c=scores[i,j];d=scores[j,i]
 k=a+b-c-d
 return dict(puntos=(1+np.sign(k))*.5,con_apoyo=k>0,contra=k<0,indefinido=k==0,
       dos=(a*b)>0,dos_invertidas=(c*d)>0,alguna=(a+b)>0,ninguna_opcion=(a+b+c+d)==0,
       ambas_opciones_mencionadas=((a+d)>0)&((b+c)>0),
       aciertos_cond=(a+b),opciones=(a+b+c+d))
def eval_list(z,leave,obs,tests,pairs,track):
 d=z['idx'];who=z['person'];tg=z['targets'];asked=z['words'];data=z['pairs']
 assert len(set(tg+asked))==12
 meta=dict(persona=who,sesion=z['session'],estudio=z['key'],formato=z['mode'],lista=z['number'],con_cuentas=z['numeric']>0)
 inv=np.argsort(d);responses=choices(z,'anotada')
 P=leave(z['key'],z['mode'],who)[0]
 A=np.eye(6)[d];y=np.arange(6)
 values0={}
 for tag,raw in [('anotada',responses),('primera',choices(z,'primera')),('ultima',choices(z,'ultima'))]:
  mat=(np.array(raw)[:,None]==np.array(tg)[None,:]).astype(int)
  if tag=='anotada':
   truth=mat.diagonal()
   for k,(i,j)in enumerate(zip(d,z['dirs'])):
    v=raw[k];rec=[clean(u['resp_word'])for u in z['rec'][k]]
    poses=[l for l,a in enumerate(data)if v in a]
    by=poses[0]if poses else -1
    last=5 if i%2 else 4
    code=val(z['p'][k].get('correct'))
    cnt=int(code in [0,1])
    prv=z['a'][i]
    obs.append(dict(**meta,posicion=i+1,pregunta=k+1,segundo=j,emision=bool(v),acierto=truth[k],
         propia=v==asked[k],otra_pareja=by>=0 and by!=i,otra_respuesta=mat[k].sum()-truth[k],
         ultima=by==5 and i!=5,quinta=by==4 and i!=4,primera=by==0 and i!=0,
         ultima_elegible=by==last and last!=i,ultima_respuesta=v==tg[inv[last]]and last!=i,
         ajena=by==-1 and bool(v),omision=v=='',en_rec=v in rec,rec_con_palabra=bool(rec),
         rec_cualquiera=tg[k]in rec,rec_primera=bool(rec)and tg[k]==rec[0],
         rec_igual=bool(rec)and v==rec[0],duplicada=bool(v)and v in raw[:k],
         correcta_oficial=code if cnt else np.nan,contradiccion=cnt and code!=truth[k],
         demora=z['b'][k]-prv))
    assert sum([bool(truth[k]),v==asked[k],by>=0 and by!=i,by==-1 and bool(v),v==''])==1
  values0[tag]=mat
 any0=[{clean(v['resp_word'])for v in z['rec'][k]}for k in range(6)]
 values0['cualquier_voz']=np.array([[int(t in rec)for t in tg]for rec in any0])
 values0['siempre_ultima']=np.eye(6,dtype=int)[np.repeat(inv[-1],6)]
 values0['ultima_paridad']=np.eye(6,dtype=int)[inv[4+y%2]]
 values0['solo_paridad']=np.array((y[:,None]%2)==(d[None,:]%2),dtype=int)
 values0['en_orden']=np.eye(6,dtype=int)[inv]
 values0['inverso']=np.eye(6,dtype=int)[inv[::-1]]
 values0['otros_sujetos']=np.eye(6,dtype=int)[inv[P]]
 for tag,mat in values0.items():
  g=grade(mat)
  if tag=='anotada':
   assert np.all(g['dos']==(mat[I,I]*mat[J,J]>0))
   # All 36 ways to permute the six candidate answers while respecting the observable schedule.
   fake=mat[:,ORDERS].transpose(1,0,2)
   a=fake[:,I,I]+fake[:,J,J]-fake[:,I,J]-fake[:,J,I]
   null=(1.+np.sign(a))*.5
   assert np.isclose(null[:,MATCH].mean(),.5)
   track.append(dict(**meta,nulo=null.mean(),nulo_misma=null[:,MATCH].mean(),nulo_opuesta=null[:,~MATCH].mean(),
                 original=g['puntos'].mean(),original_misma=g['puntos'][MATCH].mean(),
                 original_opuesta=g['puntos'][~MATCH].mean()))
   for ix,(i,j)in enumerate(zip(I,J)):
    pairs.append(dict(**meta,paridad=MATCH[ix],d_lugares=abs(d[i]-d[j]),d_pistas=j-i,
           mismo_lado=z['dirs'][i]==z['dirs'][j],contiene_ultima=5 in (d[i],d[j]),**{k:v[ix]for k,v in g.items()}))
  for parity,sel in [('todas',np.ones(15,bool)),('misma',MATCH),('opuesta',~MATCH)]:
   info=dict(**meta,variable=tag,paridad=parity,n=sum(sel))
   for k,v in g.items():info[k]=np.sum(v[sel])
   tests.append(info)
def make(raw):
 leave=train(raw)
 obs=[];tests=[];pairs=[];track=[]
 for i,z in enumerate(raw):
  eval_list(z,leave,obs,tests,pairs,track)
  if (i+1)%500==0:print('Listas',i+1,flush=True)
 a,b,c,d=map(pd.DataFrame,(obs,tests,pairs,track))
 assert not a.duplicated(['persona','sesion','estudio','lista','posicion']).any()
 for k,v in [('conducta',a),('pruebas',b),('pares',c),('nulo',d)]:
  assert not any(j in v for j in ('probe','word','resp_word','response','targets'))
  p=C/(k+'.parquet');q=p.with_suffix('.nuevo.parquet');v.to_parquet(q,index=False);q.replace(p)
 return a,b,c,d
def metrics():
 return [pd.read_parquet(C/(k+'.parquet'))for k in ['conducta','pruebas','pares','nulo']]
def splits(t):
 a=t[t.estudio=='ds005059'];b=t[t.estudio=='ds005494']
 shared=set(a.persona)&set(b.persona)
 yield 'PAL1',a
 yield 'PAL1_distintos',a[~a.persona.isin(shared)]
 yield 'PAL1_compartidos',a[a.persona.isin(shared)]
 yield 'PAL2_repetidos',b[b.persona.isin(shared)]
 if len(b[~b.persona.isin(shared)]):yield 'PAL2_distintos',b[~b.persona.isin(shared)]
@lru_cache(None)
def reindex(n):return np.random.default_rng(746837).integers(0,n,(19999,n),dtype=np.int16)
def summary(v,center=0,full=True):
 a=np.asarray(v,dtype=float);x=a[np.isfinite(a)];n=len(x)
 if not n:return dict(personas=0)
 z=dict(personas=n,media=x.mean(),mediana=np.median(x),minimo=x.min(),maximo=x.max())
 if n>1:
  u=(x.sum()-x)/(n-1)
  z.update(sin_uno_min=u.min(),sin_uno_max=u.max())
  if full:
   w=x[reindex(n)].mean(1)
   z.update(li=np.quantile(w,.025),ls=np.quantile(w,.975))
 if center is not None:
  pos=int(sum(x>center+1.e-12));neg=int(sum(x<center-1.e-12))
  z.update(centro=center,superan=pos,inferiores=neg,iguales=n-pos-neg,p_signos=stats.binomtest(pos,pos+neg).pvalue if pos+neg else 1.)
 return z
def holm(p):
 x=np.asarray(p);i=np.argsort(x)
 return np.minimum(1,np.maximum.accumulate(x[i]*np.arange(len(x),0,-1))[np.argsort(i)])
def report(a,b,c,d):
 assert np.array_equal(a.groupby(['persona','estudio','sesion','lista']).size().unique(),[6])
 assert all(abs(d.nulo_misma-.5)<1.e-12)
 measures=['acierto','emision','propia','otra_pareja','otra_respuesta','ultima','quinta','primera','ultima_elegible','ultima_respuesta',
            'ajena','omision','en_rec','rec_con_palabra','rec_cualquiera','rec_primera','rec_igual','duplicada','demora']
 ans=[];positions=[];qs=[];kinds=[];raw1=[];checks=[]
 for grp,t in splits(a):
  cuts={'total':t,'primera':t[(t.pregunta==1)&(t.posicion<6)],'menos_ultima':t[t.posicion<6],
       'segunda':t[(t.pregunta==2)&(t.posicion<6)],'puede_ser_sexta':t[(t.pregunta%2==0)&(t.posicion<6)],
       'otras_elegibles':t[t.posicion<=4],'primera_no_quinta':t[(t.pregunta==1)&(t.posicion<5)],
       'con_cuentas':t[t.con_cuentas],'sin_cuentas':t[~t.con_cuentas]}
  for tag,s in cuts.items():
   if len(s)==0:continue
   v=s.groupby('persona')[measures].mean()
   for k in measures:
    ans.append(dict(poblacion=grp,subgrupo=tag,medida=k,n=len(s),total=s[k].sum(),**summary(v[k],None,tag in ('total','primera','puede_ser_sexta','primera_no_quinta'))))
  for col in ('pregunta','posicion','formato','segundo'):
   for x,s in t.groupby(col):
    z=s.groupby('persona').acierto.mean()
    positions.append(dict(poblacion=grp,por=col,nivel=x,n=len(s),aciertos=s.acierto.sum(),**summary(z,None)))
  checks.append(dict(poblacion=grp,preguntas=len(t),personas=t.persona.nunique(),emitidas=t.emision.sum(),en_transcripcion=t.en_rec.sum(),iguales_primera=t.rec_igual.sum(),
     con_palabra=t.rec_con_palabra.sum(),aciertos=t.acierto.sum(),aciertos_primera=t.rec_primera.sum(),aciertos_alguna=t.rec_cualquiera.sum(),
     oficial_contadas=t.correcta_oficial.notna().sum(),oficial_aciertos=t.correcta_oficial.sum(),discordancia_oficial=int(np.count_nonzero(t.contradiccion.to_numpy(bool)))))
 for grp,t in splits(b):
  for (tag,subset),s in t.groupby(['variable','paridad']):
   agg=s.groupby('persona').sum(numeric_only=True)
   for k in ['puntos','dos','dos_invertidas','con_apoyo','contra','indefinido','ninguna_opcion','ambas_opciones_mencionadas','alguna','aciertos_cond']:
    num=agg[k];den=agg.opciones if k=='aciertos_cond'else agg.n
    v=num/den.replace(0,np.nan)
    eval0=summary(v,.5 if k=='puntos'else None,k=='puntos'or tag=='anotada')
    qs.append(dict(poblacion=grp,lectura=tag,paridad=subset,medida=k,pares=s.n.sum(),numerador=num.sum(),denominador=den.sum(),**eval0))
 for grp,t in splits(c):
  for col in ['paridad','d_lugares','d_pistas','mismo_lado','contiene_ultima','formato','con_cuentas']:
   for (par,x),s in t.groupby(['paridad',col]if col!='paridad'else ['paridad','paridad']):
    for k in ('puntos','dos','indefinido','contra'):
     z=s.groupby('persona')[k].mean()
     kinds.append(dict(poblacion=grp,paridad=par,por=col,nivel=x,medida=k,n=len(s),**summary(z,None,grp=='PAL1')))
 for grp,t in splits(d):
  for suffix in ('','_misma','_opuesta'):
   base=t.groupby('persona')[['original'+suffix,'nulo'+suffix]].mean()
   for k,v in [('nulo',base['nulo'+suffix]),('observado',base['original'+suffix]),('ventaja',base['original'+suffix]-base['nulo'+suffix])]:
    raw1.append(dict(poblacion=grp,paridad=suffix[1:]if suffix else'todas',medida=k,n=len(t),**summary(v,0 if k=='ventaja'else None)))
 q=pd.DataFrame(qs)
 for par in ('todas','misma'):
  h=q.query("poblacion in ('PAL1','PAL2_repetidos')and lectura=='anotada'and paridad==@par and medida=='puntos'")
  assert len(h)==2
  q.loc[h.index,'holm2']=holm(h.p_signos)
 for items,k in [(checks,'transcripcion'),(ans,'respuestas'),(positions,'posicion'),(q,'asociacion'),(kinds,'cortes'),(raw1,'aleatorio')]:
  write(items,k)
 print(pd.DataFrame(checks).to_string(index=False),flush=True)
 g=q.query("poblacion in ('PAL1','PAL2_repetidos')and medida=='puntos'and lectura in ('anotada','primera','siempre_ultima','ultima_paridad','otros_sujetos','solo_paridad')and paridad in ('todas','misma')")
 print(g[['poblacion','lectura','paridad','pares','personas','media','li','ls','superan','p_signos','holm2']].round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(ans).query("poblacion=='PAL1'and subgrupo in ('total','primera','puede_ser_sexta') and medida in ('acierto','omision','ultima','quinta','ultima_elegible','ajena')")[['subgrupo','medida','n','total','media','li','ls']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':report(*(metrics()if '--resumir'in sys.argv else make(parse(False))))
