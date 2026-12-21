"""Alternative nulls for rare old partner reports, no word identities released."""
from pal74_cambio import *
from scipy.stats import binomtest
def gaind(q):
 # Compare directions, use exact sign randomization on non-zero integer counts or rates.
 v=q.loc[q!=0].to_numpy(dtype=float)
 if not len(v):return 1.
 assert len(v)<23
 n=0
 for j in range(0,2**len(v),8192):
  r=np.arange(j,min(2**len(v),j+8192))
  s=(r[:,None]>>np.arange(len(v)))&1
  n+=np.sum(abs((2*s-1)@v)>=abs(v.sum())-1.e-12)
 return n/2**len(v)
def summary1(w):
 if not len(w):return {}
 x=w.groupby('persona').agg(n=('antigua','size'),x=('antigua','sum'))
 return dict(n=len(w),k=int(x.x.sum()),personas=len(x),personas_con_error=(x.x>0).sum(),max_aporte=x.x.max(),
  min_sin_una=x.x.sum()-x.x.max(),promedio=(x.x/x.n).mean())
def shift(w):
 # Offsets sampled independently across sessions. Invalid rotations of an item to itself or target are treated as no intrusion.
 allp=np.array([1.]);exc=0;total=0
 for _,s in w.groupby('sesion'):
  t=s.sort_values(['lista','pregunta'])
  n=len(t)
  v=t.vieja.to_numpy();a=t.voz.to_numpy()
  mask=(v[None,:]!=t.pista.to_numpy()[:,None])&(v[None,:]!=t.meta.to_numpy()[:,None])
  assert mask.diagonal().all()
  match=(a[:,None]==v[None,:])&mask
  i,j=np.nonzero(match);hits=np.bincount((j-i)%n,minlength=n)
  assert hits[0]==t.antigua.sum()
  probs=np.bincount(hits)/n
  allp=np.convolve(allp,probs)
  exc+=(~mask).sum()/n;total+=n
 assert abs(allp.sum()-1)<1e-12
 exp=allp@np.arange(len(allp))
 return dict(esperado=exp,inadmisibles=exc,fraccion_inadmisible=exc/total,cola=allp[int(w.antigua.sum()):].sum(),**summary1(w))
def cup(w):
 # Candidate words are always from a different cue of the same session.
 items=[]
 for _,s in w.groupby('sesion'):
  y=s.copy()
  k=y.vieja.to_numpy()[None,:]
  v=y.voz.to_numpy()[:,None]
  allowed=(k!=k.T)&(k!=y.pista.to_numpy()[:,None])&(k!=y.meta.to_numpy()[:,None])
  def equal(k):
   x=y[k].to_numpy();return x[None,:]==x[:,None]
  old=equal('distancia')
  side=equal('era_pista')
  correct=equal('previa_correcta')
  idx=y.de_nuevo.to_numpy()[None,:];lst=y.lista.to_numpy()[:,None]
  context=np.where(np.isnan(idx),-2,np.sign(idx-lst))
  ready=(context==context.diagonal()[:,None])
  cue=equal('hoy_pista')
  cases={'todas':allowed,'uso':allowed&ready,'previa':allowed&old&side&correct,
   'ambas':allowed&old&side&correct&ready,'mas_papel':allowed&old&side&correct&ready&cue,
   'misma_lista_anterior':allowed&old&equal('anterior_lista_num'),
   'misma_lista_hoy':allowed&(idx==lst)}
  for key,sel in cases.items():
   assert not sel.diagonal().any()
   num=((k==v)&sel).sum(1)
   den=sel.sum(1)
   y['n_'+key]=den
   y['p_'+key]=num/np.where(den>0,den,np.nan)
  items.append(y)
 return pd.concat(items,ignore_index=True),list(cases)
def describe_nulls(w,which):
 q,keys=cup(w);rows=[]
 for label,s in [('todo',q),('sin_actual',q[~q.anterior_lista]),('anterior_bien',q[q.previa_correcta]),('anterior_mal',q[~q.previa_correcta]),
   ('ya_vista',q[q.antes_en_sesion]),('por_ver',q[q.despues_en_sesion]),('por_ver_o_ausente',q[q.despues_en_sesion|~q.anterior_sesion]),('misma_lista',q[q.anterior_lista])]:
  for k in keys:
   if k=='misma_lista_hoy'and label!='misma_lista':continue
   good=s.loc[s['p_'+k].notna()].copy()
   if not len(good):continue
   v=good.groupby('persona').agg(n=('antigua','size'),x=('antigua','sum'),y=('p_'+k,'sum'))
   v0=v.x/v.n-v.y/v.n
   point=summary(v0,None)
   chance=good['p_'+k].sum()
   result=dict(lectura=which,subgrupo=label,control=k,esperado=chance,efectos_perdidos=s.antigua.sum()-good.antigua.sum(),perdidas=len(s)-len(good),
    mediana_candidatas=good['n_'+k].median(),**summary1(good))
   for name in ['media','li','ls','sin_uno_min','sin_uno_max']:result['exceso_'+name]=point.get(name)
   rows.append(result)
 return rows
def bothways(past,future,tag):
 ix=['persona','sesion','lista','pregunta']
 z=past.merge(future,on=ix,suffixes=('','_f'),how='inner',validate='one_to_one')
 assert (z.pista==z.pista_f).all()and(z.voz==z.voz_f).all()
 z=z[z.vieja!=z.vieja_f]
 def calc(mask,code):
  v=mask.groupby('persona').agg(n=('antigua','size'),x=('antigua','sum'),y=('antigua_f','sum'))
  return dict(voz=tag,metodo=code,n=len(mask),igual_pista=True,anterior=v.x.sum(),posterior=v.y.sum(),
     signos_anterior=(v.x>v.y).sum(),signos_posterior=(v.x<v.y).sum(),p_orden=gaind(v.x-v.y),
     **summary((v.x-v.y)/v.n,None))
 rows=[calc(z,'misma_pregunta'),calc(z[(~z.anterior_lista)&(~z.anterior_lista_f)],'misma_sin_lista')]
 for scale in ('n','tasa'):
  def table(s):return s.groupby('persona').agg(n=('antigua','size'),x=('antigua','sum'))
  v=table(past).join(table(future).add_suffix('_f'),how='inner')
  delta=v.x/v.n-v.x_f/v.n_f if scale=='tasa'else v.x-v.x_f
  rows.append(dict(voz=tag,metodo=scale,igual_pista=False,n=v.n.sum(),n_post=v.n_f.sum(),anterior=v.x.sum(),posterior=v.x_f.sum(),
    signos_anterior=(delta>0).sum(),signos_posterior=(delta<0).sum(),p_orden=gaind(delta),**summary(delta,None)))
 return rows
def run():
 raw=filter0(parse(False))
 a=[];b=[];c=[];d=[]
 for tag in ('anotada','primera'):
  tables=[]
  for t,order in [(False,'anterior'),(True,'posterior')]:
   v=annotate(raw,t,tag);w=v.loc[v.cambio];tables.append(w)
   label=tag+'_'+order
   print(label,len(w),flush=True)
   a.extend(describe_nulls(w,label))
   for title,s in [('todas',w),('sin_lista',w[~w.anterior_lista])]:
    b.append(dict(lectura=label,subgrupo=title,**shift(s)))
  c.extend(bothways(*tables,tag))
  x,y=tables
  d.extend(check_earlier(raw,x,y,tag))
 for code,z in [('nulos_voz',a),('rotacion',b),('futuro',c),('anterioridad',d)]:write(z,code)
 print(pd.DataFrame(b).round(7).to_string(index=False),flush=True)
 print(pd.DataFrame(c)[['voz','metodo','n','anterior','posterior','personas','signos_anterior','signos_posterior','p_orden','media','li','ls']].round(6).to_string(index=False),flush=True)
 print(pd.DataFrame(a).query("lectura=='anotada_anterior' and subgrupo=='todo'")[['control','n','k','esperado','personas_con_error','min_sin_una','exceso_media','exceso_li','exceso_ls']].round(6).to_string(index=False),flush=True)
def check_earlier(raw,x,y,tag):
 prev=defaultdict(set)
 for z in dataset(raw,K):
  for p0,p1 in z['pairs']:
   prev[z['person'],p0,p1].add(z['session']);prev[z['person'],p1,p0].add(z['session'])
 seen=np.array([min(prev[q.persona,q.pista,q.vieja])<q.sesion for q in y.itertuples()])
 rows=[]
 for tt,s in [('pasado',x),('futuro_sin_previa',y.loc[~seen]),('futuro_ya_vista',y.loc[seen])]:
  rows.append(dict(voz=tag,orden=tt,**summary1(s)))
 return rows
if __name__=='__main__':run()
