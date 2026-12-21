"""External-session analysis with disjoint cell extraction, common locations and pairs kept far on both days."""
from c74_otras_matrices import *
from c74_pares_control import assignments,remove_group
import itertools
def pre(t,source,mode,exclude_frozen=False):
 r,h,c=history(t,source);P=[];valid=h&(c>0)
 for j,z in enumerate(t):
  a=make(z[source],z['x'],mode)
  if exclude_frozen:a=a[z['x']['freeze']<.5]
  Z,ok=normalization(a-a.mean(0))
  M=Z.T@Z
  assert np.isfinite(M).all()
  np.fill_diagonal(M,0.)
  P.append(M)
  valid[:,j]&=ok[r[:,j]]
 return r,h,c,valid,P
def matrix_side(t,r,k,P,j):
 ids=r[k,j]
 A=P[j][ids][:,ids]
 d=t[j]['opt']['distance'][ids][:,ids]
 cos=t[j]['opt']['cosine'][ids][:,ids]
 xy=t[j]['opt']['coord'][ids];x,y=np.triu_indices(len(k),1)
 dist=d[x,y]
 far=(d>=np.median(dist))&(cos==0);np.fill_diagonal(far,False)
 pairs=distance_bins(dist,min(20,max(2,len(x)//20)))
 a=remove_group(centered(A)[x,y],pairs)
 Q=np.zeros_like(A)
 Q[x,y]=Q[y,x]=a
 return dict(mat=Q,far=far,no_overlap=cos==0,xy=xy,distance=d,raw=A)
def pearson(a,b):
 x=a-a.mean();y=b-b.mean()
 u=np.linalg.norm(x)*np.linalg.norm(y)
 return x@y/u if u>1.e-12 else np.nan
def random0(m,cells,left,right,u,seed,B):
 n=left['mat'].shape[0]
 x,y=u
 X=np.column_stack([left['xy'],right['xy']])
 Y=cells
 rng=np.random.default_rng(seed)
 a=left['mat'][x,y];d=right['mat'];b=d[x,y]
 far=right['far'];ori=pearson(a,b)
 r=defaultdict(list)
 for how,k in assignments(X,Y,rng,B):
  pred=d[k[x],k[y]]
  ok=far[k[x],k[y]]
  if sum(ok)>=6:
   v=pearson(a[ok],b[ok]);q=pearson(a[ok],pred[ok])
  else:v=q=np.nan
  z=pearson(a,pred)
  r[how].append((ori,z,v,q,ok.sum()))
 out0=[]
 for how,t in r.items():
  values=np.array(t)
  for tag,i in [('referencia',0),('restringida',2)]:
   valid=np.isfinite(values[:,i:i+2]).all(1);cnt=sum(valid)
   if cnt==0:continue
   u=values[valid,i];v=values[valid,i+1]
   out0.append(dict(**m,permutacion=how,soporte=tag,observado=ori,observado_comun=u.mean(),aleatorio=v.mean(),
            diferencia=np.mean(u-v),cola=(1+sum(v>=u-1.e-12))/(cnt+1),repeticiones=cnt,pares_prom=values[valid,4].mean()if i else len(a)))
 return out0
def experiment(meta,t,days,mode='completa',source='counts',key='todos',tag='principal',B=0):
 r,has,c,valid,P=pre(t,source,mode,tag=='movil')
 res=[];perm=[]
 all_days=len(t);task=meta['tarea']
 target='13'if task in ('EOF','OF','CPFE')else'12'
 selected=np.arange(all_days)
 for i,j in itertools.combinations(selected,2):
  pair=days[i]+days[j]
  if kindof(tag)and pair!=target:continue
  use=selected if key!='dos'else [i,j]
  k=np.flatnonzero(valid[:,use].all(1)&(c[:,use]>=(15 if key=='quince'else 1)).all(1))
  m=dict(**meta,variante=tag,seleccion=key,estado=mode,senal=source,par=pair,n=len(k))
  base=dict(pares=0,ambos=0,r=np.nan,r_cerca=np.nan,r_bruta=np.nan,r_todas=np.nan,r_todas_lejos=np.nan,lejos_todo=0)
  if len(k)<5:res.append(dict(**m,**base));continue
  h={d:matrix_side(t,r,k,P,d)for d in use}
  x,y=np.triu_indices(len(k),1)
  a,b=h[i],h[j]
  keep=a['far'][x,y]&b['far'][x,y]
  off=a['no_overlap'][x,y]&b['no_overlap'][x,y]
  all0=np.logical_and.reduce([item['far'][x,y]for item in h.values()])
  assert np.all(keep<=off)and np.all(all0<=keep)
  def score0(sel,name='mat'):
   if sel.sum()<6:return np.nan
   return pearson(a[name][x[sel],y[sel]],b[name][x[sel],y[sel]])
  base.update(pares=len(x),ambos=keep.sum(),r=score0(keep),r_todas=score0(np.ones(len(x),bool)),
      r_bruta=score0(keep,'raw'),r_cerca=score0(~keep),sin_solape=off.sum(),r_sin_solape=score0(off),
      r_todas_lejos=score0(all0),lejos_todo=all0.sum())
  res.append(dict(**m,**base))
  if B and pair==target and np.isfinite(base['r']):
   perm.extend(random0(m,c[k],a,b,(x[keep],y[keep]),328531+meta['animal'],B))
 return res,perm
def kindof(tag):return tag in ('larga','movil','sin_recorte','positivos')
def run(task):
 r=[];p=[]
 for m,t,days in sessions(task):
  settings=[('completa','counts','todos','principal'),('conducta','counts','todos','principal'),
        ('cruda','counts','todos','principal'),('local','counts','todos','principal'),('completa','counts','quince','principal')]
  if task=='EOF':settings+=[('completa','counts','dos','principal'),('completa','positive','todos','positivos')]
  if task=='CPFE':settings+=[('completa','counts','todos','movil')]
  for i,s in enumerate(settings):
   u,v=experiment(m,t,days,*s,B=199 if i==0 else 0)
   r+=u;p+=v
  print(task,m['animal']+1,flush=True)
 if task in ('MOF','OF','CPFE','EOF'):
  alt='larga'if task=='CPFE'else 'sin_recorte'
  for m,t,days in sessions(task,int(task=='CPFE'),False):
   u,v=experiment(m,t,days,tag=alt)
   r+=u
 a,b=pd.DataFrame(r),pd.DataFrame(p)
 private(a,'replica_'+task);private(b,'replica_nulo_'+task)
 summary1(a,b,task)
def summary1(a,b,task):
 primary='12'if task=='MOF'else'13'
 cols=['variante','seleccion','estado','senal','par']
 t=[];p=[];z=[]
 for iv,v in a.groupby(cols):
  m=dict(zip(cols,iv,strict=True))
  assert len(v)==v.animal.nunique()
  for field in ('r','r_todas','r_cerca','r_bruta','r_sin_solape','r_todas_lejos'):
   ok=v[field].notna()
   k=dict(**m,medida=field,registrados=len(v),n=v[ok].n.sum(),pares=v[ok].pares.sum(),lejanos=v[ok].ambos.sum(),lejos_todo=v[ok].lejos_todo.sum())
   t.append(dict(**k,**fit(v[field],field=='r'and m['variante']=='principal'and m['estado']=='completa'and m['seleccion']=='todos')))
 for (name,label),v in b.groupby(['permutacion','soporte']):
  p.append(dict(permutacion=name,soporte=label,n=v.n.sum(),min_repeticiones=v.repeticiones.min(),observado=v.observado.mean(),
      intervalo=v.observado_comun.mean(),perm=v.aleatorio.mean(),cola_hasta05=sum(v.cola<=.05),**fit(v.diferencia)))
 x,y=pd.DataFrame(t),pd.DataFrame(p)
 test=x.query("variante=='principal'and seleccion=='todos'and estado=='completa'and medida=='r'and par==@primary")
 checked=y.query("permutacion=='mixto'and soporte=='restringida'")
 assert len(test)==len(checked)==1
 for name,h in [('parejas',test),('control',checked)]:
  sel=['n_animales','n','media','li','ls','minimo','maximo','positivos','sin_uno_min','sin_uno_max','p_signos']
  z.append(dict(tarea=task,par=primary,prueba=name,**h.iloc[0][sel].to_dict()))
 z=pd.DataFrame(z);z['holm2']=holm(z.p_signos)
 print(z.round(6).to_string(index=False),flush=True)
 for name,tmp in [('replica',x),('replica_control',y),('replica_prueba',z)]:out(tmp,name+'_'+task)
 print(x.query("variante=='principal'and estado=='completa'and medida=='r'and seleccion=='todos'")[['par','n_animales','n','lejanos','positivos','media','li','ls','p_signos']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
 for task in sys.argv[1:]or ['EOF','MOF','CPFE','OF']:run(task)
