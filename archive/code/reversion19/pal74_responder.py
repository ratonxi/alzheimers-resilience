"""Across-session discrimination of response availability versus identity. No patient or word output."""
from pal74_fiabilidad import voice
from pal74_historia import session_labels
from pal74_actividad import *
from dataclasses import dataclass
@dataclass(frozen=True)
class Test:
 k:str
 reg:str='total'
 pos:bool=False
 band:str=''
 option:str=''
 @property
 def minimum(self):return 8 if self.reg.startswith('total')or self.reg=='sin_ITG'else 4
CONFIGS=[Test('principal'),Test('previa',band='antes'),Test('posicion',pos=True),
    Test('ITG','ITG'),Test('ITG_ambos','ITG_dos'),Test('sin_ITG','sin_ITG'),Test('MTG','MTG'),
    Test('STG','STG'),Test('hip','hip'),Test('independientes','total_separados'),Test('theta',band='theta'),
    Test('temprana',band='temprana'),Test('tardia',band='tardia')]+[
    Test(op,option=op)for op in ('primera','cronologia','palabras','sesion_limpia','acierto_error',
    'error_omision','solo_posiciones','solo_longitud','sin_recorte','estricta','movil','invertir','emparejar')]
CONTRAST={'acierto_omision':(2,0),'error_omision':(1,0),'acierto_error':(2,1)}
A,B=I[MATCH],J[MATCH]
def rows0(i):
 e=info(i);z=e['z'];q=loaded(e);L=len(z)
 v=voice(e)
 assert np.array_equal(v.l,np.repeat(np.arange(L),6))and np.array_equal(v.clave,np.tile(np.arange(6),L))
 assert not np.any(e['c']&e['o'])
 words=np.asarray([[a['pairs'][k] for k in a['idx']] for a in z])
 assert words.shape==(L,6,2)
 locs=np.arange(L)[:,None],e['idx']
 def order(x):
  return (x[locs[0],0,locs[1]].reshape(6*L,-1),x[:,1].reshape(6*L,-1))
 signal={}
 for tag in ('alta','temprana','antes','theta','tardia'):
  x,t,ok=readout(q,tag)
  for pos,u in [(False,x),(True,t)]:signal[tag,pos]=order(u),ok
 keys=electrode(i)
 mw=np.char.str_len(words).reshape(L*6,2)
 return dict(i=i,s=e['sesion'],n=session_labels()[e['sesion']],L=L,signal=signal,pairs=keys[0],r=keys[2],
   ok=not not e['estricta'],y=np.where(e['c'],2,np.where(e['o'],0,1)).ravel(),
   alt=np.where(e['primera'],2,np.where(e['sin_palabra'],0,1)).ravel(),t=e['demora'].ravel(),
   post=~v.previa.to_numpy(),post2=~(v.previa|v.muestra).to_numpy(),w=words.reshape(-1,2),mw=mw,
   signature=[tuple(a['pairs'])for a in z],idx=e['idx'].ravel(),di=e['dirs'].ravel())
def linkage(d):
 groups=defaultdict(set)
 for r in d:
  for sig in r['signature']:groups[sig].add(r['i'])
 for r in d:r['keep']=np.repeat([len(groups[s])==1 for s in r['signature']],6)
 assert len(set(q['n']for q in d))==len(d)
 for i,a in enumerate(d):
  for b in d[:i]:
   assert not set(k for k,m in zip(a['signature'],a['keep'][::6])if m)&set(b['signature'])
def design(t,f):
 if t.option=='solo_posiciones':
  return np.column_stack((np.eye(6)[f['idx']],np.tile(np.eye(6),(f['L'],1)),np.eye(2)[f['di']]))
 if t.option=='solo_longitud':
  return np.eye(15)[np.minimum(f['mw'],14)].reshape(f['L']*6,-1)
def input0(sessions,phase,op):
 band=op.band or ('alta','temprana')[phase];ids=[];maps=[];tag=band,op.pos
 for r in sessions:
  u=r['signal'][tag][1]&r['r'][op.reg]
  nm={q:k for k,q in enumerate(r['pairs'])if u[k]};maps.append(nm)
  ids.append(set(nm))
 shared=sorted(set.intersection(*ids))
 if len(shared)<op.minimum:return
 x=[]
 for r,d in zip(sessions,maps):
  X=r['signal'][tag][0][phase][:,[d[k]for k in shared]]
  # Positional and length baselines get exactly these support masks in evaluation.
  valid=r['keep'].copy()
  if phase and op.option!='sin_recorte':valid&=r['post2'if op.option=='movil'else'post']
  y=r['alt'if op.option=='primera'else'y']
  x.append((X,valid,y))
 return x
def unit(M,mask,y,classes):
 def one(k):
  use=mask&(y==k);n=int(use.sum())
  if n<10:return None
  X=M[use]
  count=np.isfinite(X).sum(0)
  return np.nansum(X,axis=0)/np.where(count>=10,count,np.nan)
 a,b=[one(k)for k in classes]
 if a is None or b is None:return
 return a-b
def testpair(h,other,phase,o):
 assert h not in [f['i']for f in other] if isinstance(h,int)else h['i']not in [f['i']for f in other]
 if o.option=='cronologia':other=[r for r in other if r['n']<h['n']]
 if o.option=='sesion_limpia':
  if not h['keep'].all():return
  other=[r for r in other if r['keep'].all()]
 if o.option=='estricta':
  if not h['ok']:return
  other=[r for r in other if r['ok']]
 if not other:return
 parts=input0([h]+other,phase,o)
 if parts is None:return
 (X,use,y),tr=parts[0],parts[1:]
 M,mask,Y=[np.concatenate(z)for z in zip(*tr)]
 assert len(M)==sum(r['L']for r in other)*6
 cls=CONTRAST.get(o.option,CONTRAST['acierto_omision'])
 if o.option=='invertir':cls=cls[::-1]
 base=unit(M,mask,Y,cls)
 if base is None:return
 l=np.arange(h['L'])[:,None]*6
 aa=(l+A).ravel();bb=(l+B).ravel()
 keep=use[aa]&use[bb]&(y[aa]!=y[bb])
 a=aa[keep];b=bb[keep]
 if not len(a):return
 u,v=np.where(y[a]>y[b],a,b),np.where(y[a]>y[b],b,a)
 if o.option=='emparejar':
  mask2=y[v]==1
  # Only test two spoken responses. Match first word times within 0.25 s.
  qt=np.flatnonzero(mask2)
  take=qt[np.abs(h['t'][u[qt]]-h['t'][v[qt]])<=.25];u=u[take];v=v[take]
  if not len(u):return
 W=np.broadcast_to(base,(len(u),X.shape[1]))
 extra=np.zeros(len(u),int)
 if o.option=='palabras':
  tw=np.concatenate([f['w']for f in other])
  W=np.full_like(W,np.nan)
  for j,(p,q)in enumerate(zip(u,v)):
   four=np.unique(h['w'][[p,q]])
   assert len(four)==4
   clear=mask&~np.isin(tw,four).any(1);extra[j]=mask.sum()-clear.sum()
   assert not set(tw[clear].ravel()).intersection(four)
   w=unit(M,clear,Y,cls)
   if w is not None:W[j]=w
 common=np.isfinite(W)&np.isfinite(X[u])&np.isfinite(X[v])
 num=common.sum(1)
 keep=num>=max(o.minimum,X.shape[1]*.8)
 if not keep.any():return
 if o.option.startswith('solo_'):
  W=unit(np.concatenate([design(o,r)for r in other]),mask,Y,cls)
  X=design(o,h)
  W=np.broadcast_to(W,(len(u),X.shape[1]))
  common=np.ones_like(W,bool)
 def normalized(x):
  x=np.where(common,x,0.)
  n=np.linalg.norm(x,axis=1)
  return x/np.where(n>1.e-10,n,1.)[:,None]
 s1=(normalized(X[u])*normalized(W)).sum(1);s0=(normalized(X[v])*normalized(W)).sum(1)
 assert np.isfinite(s1+s0).all()
 delta=s1-s0;votes=.5+.5*np.sign(np.where(abs(delta)<1.e-12,0.,delta))
 cat=np.select([(y[u]==hi)&(y[v]==lo)for hi,lo in CONTRAST.values()],list(CONTRAST),default='x')
 assert all(cat!='x') and np.all(u//6==v//6) and np.all((u-v)%2==0)
 if phase and o.option!='sin_recorte':assert h['post'][u].all()and h['post'][v].all()
 return pd.DataFrame(dict(sesion=h['s'],fase=('estudio','pregunta')[phase],modelo=o.k,
   clase=cat,pares_usados=num,pares_posibles=parts[0][0].shape[1],quito=extra,u=u,v=v,
   valor=votes,diferencia=delta,entrenamiento=int(mask.sum())-extra,sesiones=len(other))).loc[keep]

def analyze():
 all0=[];sizes=[]
 for who,indices in groups0().items():
  if len(indices)<2:continue
  sessions=[rows0(i)for i in indices]
  linkage(sessions)
  for s in sessions:
   sizes.append(dict(persona=who,sesion=s['s'],orden=s['n'],listas=s['L'],quitadas=np.sum(~s['keep'])//6,
    montadas=len(s['pairs']),n_sesiones=len(sessions)))
   others=[f for f in sessions if f['s']!=s['s']]
   for phase,o in itertools.product((0,1),CONFIGS):
    result=testpair(s,others,phase,o)
    if result is not None:all0.append(result.assign(persona=who))
 x=pd.concat(all0,ignore_index=True);sizes=pd.DataFrame(sizes)
 keys=['persona','sesion','fase','u','v']
 assert not x.duplicated(keys+['modelo']).any()
 a=x[x.modelo=='principal'].set_index(keys);b=x[x.modelo=='invertir'].set_index(keys)
 assert a.index.equals(b.index)and np.all(a.valor+b.valor==1)and np.allclose(a.diferencia,-b.diferencia)
 assert not x.loc[x.modelo=='emparejar','clase'].ne('acierto_error').any()
 assert not sizes.duplicated(['persona','orden']).any()
 local_df(x,'responder');local_df(sizes,'responder_tamano')
 return x,sizes
def agg(g,level=.5,p=True):
 y=g.to_numpy(float)
 res=summary(y,level)
 if len(y)>1 and p:res['p_inversion']=signs(y-level)
 return res
def summarize(x,sizes):
 keep=['fase','modelo','clase']
 by=x.groupby(keep+['persona']).agg(n=('valor','size'),tasa=('valor','mean'),delta=('diferencia','mean'),
    ses=('sesion','nunique'),entr=('entrenamiento','mean'),usados=('pares_usados','mean'),quitados=('quito','mean')).reset_index()
 out=[]
 for (phase,op,cat),g in by.groupby(keep):
  h=g[g.n>=10]
  t=dict(fase=phase,modelo=op,clase=cat,disponibles=len(g),pares_iniciales=g.n.sum(),sesiones=h.ses.sum(),pares=h.n.sum(),
   entrenamiento=h.entr.mean(),canales=h.usados.mean(),ejemplos_excluidos=h.quitados.mean(),dif=h.delta.mean(),
   **agg(h.tasa,p=op in ('principal','previa','ITG','posicion','palabras','cronologia','emparejar','acierto_error','error_omision')))
  out.append(t)
 t=pd.DataFrame(out)
 a=t[t.modelo=='principal'].copy()
 assert len(a)==6 and a.p_inversion.notna().all()
 a['holm6']=holm(a.p_inversion.to_numpy())
 write(a,'eje_seis');write(t,'eje_anexo')
 comp=[]
 def append(id0,label,x,y):
  ref=pd.concat([x.rename('a'),y.rename('b')],axis=1).dropna()
  if len(ref)<2:return
  comp.append(dict(**id0,comparacion=label,primera=ref.a.mean(),segunda=ref.b.mean(),**agg(ref.a-ref.b,0,False)))
 m=by[by.n>=10].set_index(['fase','modelo','clase','persona']).sort_index()
 def find(a,b,c):
  try:return m.loc[(a,b,c),'tasa']
  except KeyError:return pd.Series(dtype=float)
 for f in ('estudio','pregunta'):
  for o in [r.k for r in CONFIGS]:
   get=lambda k:find(f,o,k)
   append(dict(fase=f,modelo=o),'error_om_menos_ac_error',get('error_omision'),get('acierto_error'))
   append(dict(fase=f,modelo=o),'ac_om_menos_error_om',get('acierto_omision'),get('error_omision'))
  for op in ('previa','posicion','solo_posiciones','solo_longitud','sin_ITG','ITG','cronologia','palabras','acierto_error','error_omision','emparejar'):
   for c in CONTRAST:
    append(dict(fase=f,modelo=op),'principal_menos_'+op+'_'+c,find(f,'principal',c),find(f,op,c))
 for c in CONTRAST:
  append(dict(fase='dos',modelo='principal'),'estudio_menos_pregunta_'+c,find('estudio','principal',c),find('pregunta','principal',c))
 df=pd.DataFrame(comp)
 write(df,'eje_comparar')
 write([dict(personas=sizes.persona.nunique(),sesiones=len(sizes),listas=sizes.listas.sum(),descartes=sizes.quitadas.sum(),
   sesiones_afectadas=sizes.quitadas.gt(0).sum(),sin_listas=sizes.listas.eq(sizes.quitadas).sum(),
   min_sesiones=sizes.n_sesiones.min(),max_sesiones=sizes.n_sesiones.max(),revisiones=len(x),pares=x.modelo.eq('principal').sum())],'eje_soporte')
 print(a[['fase','clase','personas','pares','media','li','ls','p_inversion','holm6']].round(5).to_string(index=False))
if __name__=='__main__':
 summarize(*((here('responder'),here('responder_tamano'))if '--resumir'in sys.argv else analyze()))
