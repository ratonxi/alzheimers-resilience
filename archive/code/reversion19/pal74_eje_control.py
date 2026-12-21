"""Independent check of PAL signal classifiers. Rebuild features from spectral energies and event tables."""
from pal74_matrices import *
from pal74_fiabilidad import voice
def standard(q,t):
 r=q['bands'][:,:,3,0].astype(float)
 ok=(q['flags'][:,:,3]==0)&(r>0)
 if t==0:
  last=q['bands'][:,:,4,0].astype(float)
  ok&=(q['flags'][:,:,4]==0)&(last>0)
  r=(r+last)/2.
 L=len(r)//12
 r=r.reshape(L,12,-1);ok=ok.reshape(L,12,-1)
 valid=np.ones(r.shape[-1],bool)
 x=np.full(r.shape,np.nan)
 for block in (slice(6),slice(6,12)):
  for k in range(r.shape[-1]):
   passed=ok[:,block,k];v=np.log(r[:,block,k][passed])
   if len(v)*10<passed.size*9:valid[k]=False;continue
   p=np.median(v);s=1.4826*np.median(np.abs(v-p))
   if s==0:s=np.std(v)
   y=np.clip(v,p-6*s,p+6*s)
   if np.std(y)<=1.e-10:valid[k]=False;continue
   x[:,block,k][passed]=(y-y.mean())/y.std()
 return x[:,t*6:(t+1)*6,:],valid
def rebuild(i):
 e=info(i);z=e['z'];q=loaded(e)
 w=[tuple(itertools.chain(*a['pairs'])) for a in z]
 got=voice(e);timing=got.previa.to_numpy().reshape(-1,6)
 trial=[];nm=electrode(i)[0]
 art=0
 for phase in (0,1):
  x,good=standard(q,phase)
  nc=[nm[j]for j in np.flatnonzero(good)]
  rec=[]
  # Iterate over original study periods, look up each cue by its text in this list.
  for l,a in enumerate(z):
   for j,(key,value) in enumerate(a['pairs']):
    idx=[k for k,t in enumerate(a['words'])if t in (key,value)]
    assert len(idx)==1
    k=idx[0]
    target=value if a['words'][k]==key else key
    answer=clean(a['p'][k]['resp_word'])
    if answer and not a['rec'][k]and not phase:art+=1
    y=2 if target==answer else 1 if answer else 0
    if phase and timing[l,k]:continue
    rec.append((w[l],l,k,y,x[l,j if phase==0 else k,good]))
  trial.append((nc,rec))
 return e['sesion'],w,trial,art
def check(who,ix):
 sessions=[rebuild(i)for i in ix]
 rec=[]
 for phase in (0,1):
  repeats=Counter(s for _,v,_,_ in sessions for s in set(v))
  common=sorted(set.intersection(*(set(t[phase][0])for _,_,t,_ in sessions)))
  if len(common)<8:continue
  t=defaultdict(list)
  for s,l,b,d in sessions:
   names,raw=b[phase]
   index=[names.index(i)for i in common]
   for signature,ls,k,y,x in raw:
    if repeats[signature]>1:continue
    t[s].append((ls,k,y,x[index]))
  for session,study in t.items():
   tr={k:[a[-1]for h in t if h!=session for a in t[h] if a[2]==k]for k in (0,2)}
   if min(map(len,tr.values()))<10:continue
   w=[];hi=np.array(tr[2]);lo=np.array(tr[0])
   for j in range(len(common)):
    a,b=[r[np.isfinite(r)]for r in (hi[:,j],lo[:,j])]
    w.append(np.mean(a)-np.mean(b)if min(len(a),len(b))>=10 else np.nan)
   w=np.asarray(w)
   L=defaultdict(list)
   for l,j,c,powr in study:L[l,j%2].append((j,c,powr))
   for (l,parity),obs in L.items():
    for a,b in itertools.combinations(obs,2):
     (j,c,y),(k,d,z)=sorted((a,b),key=lambda q:-q[1])
     if c==d:continue
     m=np.isfinite(y+z+w)
     if m.sum()<max(8,.8*len(w)):continue
     def dot(x):
      f,g=x[m],w[m]
      return np.dot(f,g)/(np.linalg.norm(f)*np.linalg.norm(g))if min(np.linalg.norm(f),np.linalg.norm(g))>1.e-10 else 0.
     dif=dot(y)-dot(z)
     rec.append(dict(persona=who,sesion=session,fase=('estudio','pregunta')[phase],clase={(2,0):'acierto_omision',(1,0):'error_omision',(2,1):'acierto_error'}[c,d],
          u=l*6+j,v=l*6+k,elegibles=m.sum(),delta=dif,punto=.5 if abs(dif)<1.e-12 else float(dif>0)))
 return pd.DataFrame(rec),sum(w[-1]for w in sessions)
def run():
 v=[check(who,ix)for who,ix in groups0().items()if len(ix)>1]
 t=pd.concat([x for x,_ in v],ignore_index=True);a=here('responder').query("modelo=='principal'")
 rec=t.merge(a,how='outer',on=['persona','sesion','fase','clase','u','v'],validate='one_to_one',indicator=True)
 assert len(rec)==len(a)==len(t) and rec._merge.eq('both').all()
 assert (rec.punto==rec.valor).all()and(rec.elegibles==rec.pares_usados).all()
 assert abs(rec.delta-rec.diferencia).max()<1.e-12
 r=[]
 for (f,c),g in rec.groupby(['fase','clase']):
  h=g.groupby('persona').punto.agg(['mean','size']);h=h[h['size']>=10]
  r.append(dict(fase=f,clase=c,pares=len(g),personas=len(h),incluidos=h['size'].sum(),acierto=h['mean'].mean(),
   diferencia_max=abs(g.diferencia-g.delta).max(),diferencias_signo=(g.punto!=g.valor).sum(),sin_primera_todos=sum(k for _,k in v)))
 write(r,'eje_verificacion')
 print(len(t),sum(k for _,k in v),abs(rec.delta-rec.diferencia).max())
if __name__=='__main__':run()
