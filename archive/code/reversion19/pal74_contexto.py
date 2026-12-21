"""Conditional event specificity versus list state. Exploratory, one participant per inference unit."""
from pal74_responder import *
def event_score(h,others,tag):
 parts=input0([h]+others,0,Test(tag,band=tag))
 if parts is None:return
 (X,use,y),tr=parts[0],parts[1:]
 M,mask,Y=[np.concatenate(z)for z in zip(*tr)]
 w=unit(M,mask,Y,(2,0))
 if w is None:return
 valid=np.isfinite(X)&np.isfinite(w)
 def normalize(x):
  x=np.where(valid,x,0.);n=np.linalg.norm(x,axis=1)
  return x/np.where(n>1.e-10,n,1.)[:,None]
 take=use&(valid.sum(1)>=max(8,.8*X.shape[1]))
 return np.where(take,(normalize(X)*normalize(w)).sum(1),np.nan)
def observed():
 records=[]
 for who,indices in groups0().items():
  if len(indices)<2:continue
  sessions=[rows0(i)for i in indices]
  linkage(sessions)
  for s in sessions:
   l=np.array([q['number']for q in info(s['i'])['z']])
   assert (np.diff(l)>0).all()
   for op in ('todas','pasadas'):
    tr=[r for r in sessions if r['i']!=s['i']and(op=='todas'or r['n']<s['n'])]
    if not tr:continue
    u,v=[event_score(s,tr,tag)for tag in ('alta','antes')]
    if u is None or v is None:continue
    n=s['L']
    z=pd.DataFrame(dict(persona=who,sesion=s['s'],orden=op,lista=np.repeat(l,6),ensayo=np.arange(n*6),
      estudio=s['idx'],turno=np.tile(np.arange(6),n),lado=s['di'],resultado=s['y'],acierto=s['y']==2,post=u,pre=v))
    records.append(z.dropna())
 t=pd.concat(records,ignore_index=True)
 assert not t.duplicated(['persona','sesion','orden','lista','turno']).any()
 local_df(t,'contexto')
 return t
def onehot(code):
 u,v=np.unique(code,return_inverse=True)
 return np.eye(len(u))[v]
def ortho(x,mat):
 # SVD of the complete design; disconnected components and empty strata are allowed.
 B=np.column_stack(mat);q,s,_=np.linalg.svd(B,full_matrices=False)
 r=int(np.sum(s>1.e-9))
 q=q[:,:r];a=x-q@(q.T@x)
 assert np.max(abs(a.T@B))<1.e-8
 return a,len(q)-r
def cor(x,y):
 den=np.linalg.norm(x)*np.linalg.norm(y)
 return (x@y)/den if den>1.e-10 else np.nan
def residual(g,adjust):
 if not len(g):return np.empty((0,3)),0
 x=g[['acierto','post','pre']].to_numpy(dtype=float)
 li,st,qt,si=[g[k].to_numpy()for k in ('lista','estudio','turno','lado')]
 total=np.ones((len(g),1))
 mat={'lista':[onehot(li)],'sesion':[total],'posiciones':[onehot(li),onehot(st),onehot(qt),onehot(si)],
   'exacto':[onehot(li),onehot((st*6+qt)*2+si)],'sin_lista':[onehot((st*6+qt)*2+si)]}[adjust]
 return ortho(x,mat)
def score(p,met,state,y,df,n=None):
 if df<10:return
 post=cor(y[:,0],y[:,1]);pre=cor(y[:,0],y[:,2])
 if np.isfinite(post+pre):p.append(dict(**state,medida=met,post=post,pre=pre,dif=post-pre,n=len(y)if n is None else n,df=df))
def events(t,out):
 for (who,hist),g in t.groupby(['persona','orden']):
  for cat,h in [('omision',g[g.resultado!=1]),('error',g[g.resultado!=0]),('todo',g)]:
   state=dict(persona=who,orden=hist,contraste=cat)
   for op in ('exacto','lista','posiciones','sesion','sin_lista'):
    rs=[residual(b,op) for _,b in h.groupby('sesion')if len(b)]
    if not rs:continue
    r=np.vstack([q[0]for q in rs])
    score(out,op,state,r,sum(q[1]for q in rs))
def bylist(t,out):
 q=t.groupby(['orden','persona','sesion','lista']).agg(n=('post','size'),tasa=('acierto','mean'),
     post=('post','mean'),pre=('pre','mean')).reset_index()
 q=q[q.n==6]
 for (mode,who),g in q.groupby(['orden','persona']):
  z=defaultdict(list)
  for s,h in g.groupby('sesion'):
   if len(h)<2:continue
   x=h.sort_values('lista')
   T=x[['tasa','post','pre']].to_numpy()
   z['nivel'].append(T-T.mean(0))
   adj=np.diff(x.lista)==1
   if not adj.any():continue
   a,b=T[:-1][adj],T[1:][adj]
   z['cambio'].append(b-a)
   a=a-a.mean(0);b=b-b.mean(0)
   z['actual'].append(b)
   z['anterior'].append(np.column_stack([b[:,0],a[:,1:]]))
   z['siguiente'].append(np.column_stack([a[:,0],b[:,1:]]))
   z['autocorrelacion'].append(np.column_stack([b[:,0],a[:,0],a[:,0]]))
   z['autocorrelacion_senal'].append(np.column_stack([b[:,1],a[:,1],a[:,1]]))
   z['autocorrelacion_previa'].append(np.column_stack([b[:,2],a[:,2],a[:,2]]))
  for m,blocks in z.items():
   r=np.vstack(blocks)
   score(out,m,dict(persona=who,orden=mode,contraste='listas'),r,len(r))
def rectangles(t):
 out=[]
 for (who,op),g in t.groupby(['persona','orden']):
  for cat,r in [('omision',g[g.resultado!=1]),('error',g[g.resultado!=0])]:
   scores=[]
   for s,h in r.groupby('sesion'):
    opposite=defaultdict(list)
    for l,a in h.groupby('lista'):
     for u,v in itertools.combinations(a.sort_values('estudio').itertuples(),2):
      if u.acierto==v.acierto or u.estudio%2!=v.estudio%2:continue
      key=(u.estudio,v.estudio,u.turno,v.turno,u.lado,v.lado)
      sig=np.array([u.post-v.post,u.pre-v.pre])
      for y,w in opposite[key]:
       if y!=u.acierto:scores.append((sig-w)*(1 if u.acierto else -1))
      opposite[key].append((u.acierto,sig))
   if scores:
    a,b=.5+.5*np.sign(np.asarray(scores).T)
    out.append(dict(persona=who,orden=op,contraste=cat,n=len(scores),post=a.mean(),pre=b.mean(),dif=a.mean()-b.mean()))
 return pd.DataFrame(out)

def report(t):
 s=[];events(t,s);bylist(t,s)
 g=pd.DataFrame(s);local_df(g,'contexto_resultados')
 rows=[]
 for (k,c,o),x in g.groupby(['medida','contraste','orden']):
  for field in ('post','pre','dif'):
   primary=(o=='todas'and((k=='exacto'and c in ('omision','error')and field in ('post','dif'))or
          (k in ('nivel','cambio')and c=='listas'and field=='post')))
   rows.append(dict(medida=k,contraste=c,orden=o,senal=field,n=x.n.sum(),grados=x.df.sum(),principal=primary,
    **agg(x[field],0,primary)))
 v=pd.DataFrame(rows);a=v[v.principal].copy()
 assert len(a)==6 and a.p_inversion.notna().all()
 a['holm6']=holm(a.p_inversion.to_numpy())
 write(a,'contexto_seis');write(v,'contexto_anexo')
 z=rectangles(t);u=[]
 if len(z):
  local_df(z,'rectangulos')
  for (k,b),x in z.groupby(['orden','contraste']):
   w=x[x.n>=10]
   for tag in ('post','pre','dif'):
    u.append(dict(orden=k,contraste=b,senal=tag,disponibles=len(x),total=x.n.sum(),n=w.n.sum(),**agg(w[tag],0. if tag=='dif'else .5,False)))
 write(u or [dict(disponibles=0,total=0)],'rectangulos')
 print(a[['medida','contraste','senal','personas','n','grados','media','li','ls','p_inversion','holm6']].round(5).to_string(index=False))
if __name__=='__main__':report(here('contexto') if '--resumir'in sys.argv else observed())
