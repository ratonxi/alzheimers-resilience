"""Animal cross-fitting and time/behavior controls for C74_MAPA. The original weights are not replaced."""
from c74_espacio import *
from c74_pruebas import fit,holm,present
GRID=np.array([0.,.01,.025,.05,.1,.2,.4,.7,1])
VAR=['propio','ventaja','condicional','ventaja_cond','exceso','otros','otros_cond']
POP=('tres','cero','tres15','quinto','cinco')
def trials(x,choose=None):
 lab=spatial(x,6)[0]
 group=np.digitize(x['speed'],[2,5])*2+(x['r']>=.8)
 if choose is None:choose=np.ones(len(lab),bool)
 wc=np.bincount(group[choose]*36+lab[choose],weights=x['dt'][choose],minlength=216).reshape(6,36)
 w=wc.sum(axis=0)/wc.sum()
 wc/=np.maximum(1.e-12,wc.sum(axis=1,keepdims=True))
 ix=x['frame'];ok=choose[ix]
 return w,wc,lab,group,ix[ok],x['com'][ok]
def predict(train,ts,alpha):
 g,n=model(train)
 w,wc,lab,group,ix,j=ts
 u=g/(g@w)[:,None]
 l=np.log2(1+alpha*(u-1))
 base=np.log2(np.maximum(1.e-300,np.exp2(l)@wc.T))
 cn=neighbors(n)
 assert np.allclose(np.exp2(l)@w,1)
 available=np.unique(group[ix])
 assert abs(base[:,available]).max()<80
 return [l,cn@l,base,cn@base,l@wc.T]
def values(pred,ts,offset_ix=None):
 l,o,b,h,f=pred
 _,_,lab,group,a,j=ts
 t=a if offset_ix is None else offset_ix
 g=group[t]
 z=l[j,lab[t]];q=o[j,lab[t]];s=z-b[j,g];p=q-h[j,g]
 return np.stack((z,z-q,s,s-p,z-f[j,g],q,p),axis=1)
def by_unit(vals,ts,n):
 j=ts[-1];cnt=np.bincount(j,minlength=n)
 return np.stack([np.bincount(j,weights=y,minlength=n)for y in vals.T],axis=1)/np.maximum(cnt,1)[:,None]
def avg(a,k):
 return dict(n=int(k.sum()),**dict(zip(VAR,(a[k].mean(0) if k.any()else [np.nan]*len(VAR)),strict=True)))
def trial_set(g):
 sel=g[0]['accepted'];q=[ofseries(z,sel)for z in g]
 y=number(g)[sel]
 return q,y,states(y)
def all_scores():
 rows=[];cv=[]
 for meta,g,ids in groups():
  q,y,st=trial_set(g);b=[tabulate(x)for x in q];T=[trials(x)for x in q]
  for i,j in [(0,1),(0,2),(2,0),(1,2)]:
   tag=str(i+1)+str(j+1)
   ok=(y[:,i]>0)&(y[:,j]>0)
   for lam in GRID:
    pred=predict(b[i],T[j],lam)
    v=by_unit(values(pred,T[j]),T[j],len(ok))
    if lam==1:
     base=metrics(b[i],b[j])
     for k in ('propio','ventaja','otros'):assert np.allclose(v[:,VAR.index(k)],base[k])
    for key in POP:
     r=avg(v,ok&st[key])
     rows.append(dict(**meta,par=tag,seleccion=key,peso=float(lam),**r))
     if i==0 and j==1 and key=='tres':cv.append(dict(animal=meta['animal'],peso=float(lam),s=r['propio']))
  for i,x in enumerate(q):
   half=(np.floor((x['t']-5)/30).astype(int)%2)==0
   A,B=[tabulate(x,6,choose)for choose in (half,~half)]
   U,V=[trials(x,choose)for choose in (half,~half)]
   valid=(A[1].sum(1)>0)&(B[1].sum(1)>0)
   for lam in GRID:
    m=by_unit(values(predict(A,V,lam),V),V,len(y))
    n=by_unit(values(predict(B,U,lam),U),U,len(y))
    for key in POP:
     rows.append(dict(**meta,par=str(i+1)*2,seleccion=key,peso=float(lam),**avg((n+m)/2,valid&st[key])))
  print('mapas',meta['animal']+1,flush=True)
 a=pd.DataFrame(cv).pivot(index='animal',columns='peso',values='s')
 assert not a.isna().any().any() and np.array_equal(a.columns,GRID)
 scales={i:float(a.drop(i).mean().idxmax()) for i in a.index}
 t=pd.DataFrame(rows);t['elegido']=t.peso==t.animal.map(scales)
 private(t,'calibracion')
 distrib=[dict(peso=v,media_12=a[v].mean(),ratones=np.count_nonzero(np.array(list(scales.values()))==v))for v in GRID]
 out(distrib,'calib_pesos')
 cv=t[t.elegido]
 core=cv[(cv.par=='13')&cv.seleccion.isin(['tres','cero'])]
 z=[]
 for key,u in core.groupby('seleccion'):
  for k in VAR[:3]:
   z.append(dict(seleccion=key,medida=k,n=int(u.n.sum()),**fit(u[k])))
 o=pd.DataFrame(z);o['holm6']=holm(o.p_signos);out(o,'calib_prueba')
 print(o[['seleccion','medida','n','n_animales','media','li','ls','p_signos','holm6']].round(5).to_string(index=False),flush=True)
 out(present(cv,['par','seleccion'],VAR,['n']),'calib_cruzada')
 sel=t.query("seleccion in ('tres','cero')and par in ('11','12','13','31','33')")
 out(present(sel,['par','seleccion','peso'],VAR[:3],['n']).query("grupo=='todos'"),'calib_grid')
 return scales
if __name__=='__main__':all_scores()
