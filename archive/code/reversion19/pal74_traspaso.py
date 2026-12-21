"""Lock weights across participants by cortical label. No held-out record provides an outcome in fitting."""
from pal74_diagonal import *
from pal74_anadido import diffvote,splitpairs
SCHEMES=['regional','ambos','global','sin_ITG','ITG','primera']
def aggregate(i):
 e=info(i);q=loaded(e);pairs,atlas,g=electrode(i)
 common={}
 names=sorted(set(atlas.ravel())-{'n/a','','unknown'})
 for b in ('alta','antes'):
  z,valid=sample(q,b);x=z[np.arange(len(z))[:,None],0,e['idx']].reshape(-1,len(pairs))
  opts=[('global','todas',valid)]
  for name in names:
   for label,zone in [('regional',(atlas==name).any(1)),('ambos',(atlas==name).all(1)),
                    ('sin_ITG',(atlas==name).any(1)&g['sin_ITG'])]:
    if zone.sum()>=3:opts.append((label,name,zone&valid))
  for scheme,region,mask in opts:
   if mask.sum()<3:continue
   sel=x[:,mask]
   if np.any(np.isfinite(sel).sum(1)<max(3,.8*mask.sum())):continue
   v=np.nanmedian(sel,axis=1)
   assert np.isfinite(v).all()
   common[b,scheme,str(region)]=v
   if scheme=='regional'and region=='inferiortemporal':common[b,'ITG',str(region)]=v
   if scheme=='regional':common[b,'primera',str(region)]=v
 sig=[tuple(a['pairs'])for a in e['z']]
 v=dict(i=i,n=session_labels()[e['sesion']],L=len(sig),signature=sig,
    y=np.where(e['c'],2,np.where(e['o'],0,1)).ravel(),alt=np.where(e['primera'],2,np.where(e['sin_palabra'],0,1)).ravel(),
    feat=common,li=np.repeat([a['number']for a in e['z']],6),idx=e['idx'].ravel(),di=e['dirs'].ravel())
 return v
def learn(groups):
 effects=[];support=[]
 for who,indices in groups.items():
  assert len(indices)>=2
  visits=[aggregate(i)for i in indices]
  linkage(visits)
  for v in visits:
   support.append((v['L'],v['keep'].sum()//6))
   for (b,s,r),x in v['feat'].items():
    y=v['alt'if s=='primera'else'y']
    a=x[v['keep']&(y==2)];c=x[v['keep']&(y==0)]
    if min(len(a),len(c))<10:continue
    effects.append(dict(persona=who,banda=b,modelo=s,region=r,coef=a.mean()-c.mean(),a=len(a),o=len(c)))
 t=pd.DataFrame(effects)
 k=['banda','modelo','region']
 u=t.groupby(k+['persona']).coef.mean().groupby(level=k).agg(['size','mean','std'])
 v=t.groupby(k).agg(visitas=('persona','size'),aciertos=('a','sum'),omisiones=('o','sum'))
 w=u.join(v).reset_index().rename(columns={'size':'personas','mean':'peso','std':'desviacion'})
 w['entra']=w.personas>=10
 write(w,'traspaso_pesos')
 assert sum(q[0]for q in support)==2441 and sum(q[1]for q in support)==2021
 return {(a.banda,a.modelo,a.region):a.peso for a in w.itertuples()if a.entra}
def apply(v,b,s,coef):
 ks=[t for t in sorted(coef) if t[:2]==(b,s)and t in v['feat']]
 if len(ks)<(1 if s in ('ITG','global')else 2):return
 w=np.array([coef[k]for k in ks])
 assert np.linalg.norm(w)>0
 return np.stack([v['feat'][k] for k in ks],axis=1)@(w/np.linalg.norm(w)),len(w)
def unseen(coef,groups):
 runs=[];sizes=[]
 for who,indices in groups.items():
  assert len(indices)==1
  v=aggregate(indices[0])
  for scheme in SCHEMES:
   pred=apply(v,'alta',scheme,coef);prior=apply(v,'antes',scheme,coef)
   sizes.append(dict(persona=who,modelo=scheme,n=v['L'],alta=pred[1]if pred else 0,previa=prior[1]if prior else 0))
   if pred is None:continue
   x=pred[0];y=v['alt'if scheme=='primera'else'y']
   for p,label in [('interna',k)for k in CONTRAST]+[('igual','acierto_omision')]:
    use=np.isin(y,CONTRAST[label])
    h=v.copy()
    a,b=splitpairs(h,use,y,p)
    if len(a)<10:continue
    assert np.all(y[a]>y[b])
    head=dict(persona=who,modelo=scheme,medida=p+'_'+label,n=len(a),regiones=pred[1])
    val=diffvote(x[a]-x[b]).mean()
    runs.append(dict(**head,campo='posterior',valor=val))
    if prior is not None:
     pre=diffvote(prior[0][a]-prior[0][b]).mean()
     runs.append(dict(**head,campo='previa',valor=pre))
     runs.append(dict(**head,campo='diferencia',valor=val-pre))
   for band,w in [('posterior',pred),('previa',prior)]:
    if w is None:continue
    k=np.argsort(v['idx'].reshape(-1,6),axis=1)
    def by(a):return np.take_along_axis(a.reshape(-1,6),k,axis=1)
    X=by(w[0]);Y=by((y==2).astype(float))
    X=X-X.mean(0);Y=Y-Y.mean(0)
    adj=np.diff(v['li'][::6])==1
    for name,q,r in [('nivel',X,Y),('cambio',np.diff(X,axis=0)[adj],np.diff(Y,axis=0)[adj])]:
     if len(q)<10:continue
     for z in calc(q,r)or []:
      if z['medida']in ('total','mitades','resto','misma','primera_a_b','primera_b_a') and np.isfinite(z['r']):
       runs.append(dict(persona=who,modelo=scheme,medida=name+'_'+z['medida'],n=len(q),regiones=w[1],campo=band,valor=z['r']))
 t=pd.DataFrame(runs);local_df(t,'traspaso')
 g=pd.DataFrame(sizes)
 write(g.groupby('modelo').agg(personas=('persona','size'),listas=('n','sum'),disponibles=('alta',lambda a:(a>0).sum()),
  regiones_min=('alta','min'),regiones_max=('alta','max'),regiones_mediana=('alta','median'),con_previa=('previa',lambda a:(a>0).sum())).reset_index(),'traspaso_soporte')
 return t
def report2(t):
 req=list(('interna_'+l,'posterior')for l in CONTRAST)+[('interna_acierto_omision','diferencia'),('nivel_mitades','posterior'),('cambio_mitades','posterior')]
 out=[]
 for (model,measure,field),g in t.groupby(['modelo','medida','campo']):
  assert g.persona.nunique()==len(g)
  primary=model=='regional'and(measure,field)in req
  ref=.5 if measure.startswith(('interna','igual')) and field!='diferencia'else 0.
  out.append(dict(modelo=model,medida=measure,campo=field,principal=primary,n=g.n.sum(),regiones=g.regiones.mean(),**agg(g.valor,ref,primary)))
 w=pd.DataFrame(out)
 t=w[w.principal].copy()
 assert len(t)==6 and t.p_inversion.notna().all()
 t['holm6']=holm(t.p_inversion.to_numpy())
 write(t,'traspaso_seis');write(w,'traspaso_anexo')
 print(t[['campo','medida','personas','n','media','li','ls','p_inversion','holm6']].round(5).to_string(index=False))
def run():
 g=groups0();a={i:x for i,x in g.items()if len(x)>1};b={i:x for i,x in g.items()if len(x)==1}
 assert len(a)==36 and len(b)==29 and not set(a)&set(b)
 weights=learn(a)
 report2(unseen(weights,b))
if __name__=='__main__':run()
