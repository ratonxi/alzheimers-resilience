"""Aggregate-only reanalysis of Ellingford et al. 2026 figure tables. No identities inferred."""
from tau73_curvas import *
from datos_prism import get as prism, raw, col, tables
from collections import Counter
import math
from functools import lru_cache
def group(fn,name,idx,row=0):
 u,t,q=raw(F,fn,name)
 assert q['format']=='grouped'and 'replicatesCount'in q
 width=q['replicatesCount'];i=u.columns.to_numpy()
 assert i.min()>=1
 vals=u.loc[:,(i>width*idx)&(i<=width*(1+idx))].iloc[row].dropna().astype(float)
 return vals.to_numpy()
def c(fn,name,i):
 return col(F,fn,name).iloc[:,i].dropna().to_numpy()
def groups():
 out0={}
 for stage,idx in [('WT',0),('antes',1)]:
  for row,area in enumerate(['sup','prof']):
   out0[(area,stage)]=(group('2','2D',idx,row),group('2','2E',idx,row))
  out0['ca1',stage]=(c('S2','S2J_left',idx),c('S2','S2J_right',idx))
 for area,f,key in [('sup','6','6D'),('ca1','S7','S7H')]:
  for stage,idx in [('base2',0),('tras',1)]:
   out0[area,stage]=(c(f,key+'_left',idx),c(f,key+'_right',idx))
 return out0
def feasible(p,N,z,tol):
 # Find *all* integer fits counting distinct units, respecting the totals of zero-valued BIs.
 opts=[];ns=np.arange(1,N+1)
 for e in p:
  b=np.rint((1-e)*ns)
  ix=abs((1-b/ns)-e)<=tol
  opts.append(list(zip(ns[ix].tolist(),b[ix].astype(int).tolist())))
 @lru_cache(None)
 def tally(k,n,zeros):
  if k==len(opts):return int(n==0 and zeros==0)
  return sum(tally(k+1,n-v,zeros-u)for v,u in opts[k]if v<=n and u<=zeros)
 cnt=tally(0,N,z)
 if cnt>2000:return cnt,None
 res=[]
 def find(k,n,zeros,path):
  if k==len(opts):
   assert n==zeros==0
   res.append(path);return
  for v,u in opts[k]:
   if v<=n and u<=zeros and tally(k+1,n-v,zeros-u):
    find(k+1,n-v,zeros-u,path+[(v,u)])
 find(0,N,z,[])
 assert len(res)==cnt
 return cnt,np.array(res,dtype=int)
def possible_orders(t,den):
 # Pure mathematical feasibility of contiguous blocks with given counts. Not used to assign identities.
 n=den[:,0];z=den[:,1];cum=np.r_[0,np.cumsum(t==0)]
 good=[]
 for p in itertools.permutations(range(len(n))):
  i=np.array(p)
  if np.array_equal(np.diff(cum[np.r_[0,n[i].cumsum()]]),z[i]):good.append(p)
 return good
def paired(a,b):
 d=b-a;n=len(a)
 v=np.array(list(itertools.product([1,-1],repeat=n)))
 m=v@d/n
 t=stats.ttest_1samp(d,0)
 r=np.random.default_rng(814315)
 dist=d[r.integers(0,n,(19999,n))].mean(1)
 ma=d.mean();omit=(d.sum()-d)/(n-1)
 return dict(n=n,antes=a.mean(),tras=b.mean(),delta=ma,suben=sum(d>0),p_signos=exact(m),t=t.statistic,p_t=t.pvalue,
      li_boot=np.quantile(dist,.025),ls_boot=np.quantile(dist,.975),min_loo=omit.min(),max_loo=omit.max())
def matching(tag,x,y):
 z=np.isfinite(x);d=np.isfinite(y)
 x=x[z];y=y[d]
 a=np.sort(x);b=np.sort(y)
 def share(v,q):
  return sum((Counter(round(float(r),q)for r in a if r>0)&Counter(round(float(r),q)for r in b if r>0)).values())
 return dict(prueba=tag,n1=len(x),n2=len(y),n_distintos_x=len(np.unique(x)),n_distintos_y=len(np.unique(y)),
       mismo_orden=np.array_equal(x,y),mismos_valores=np.array_equal(a,b),
       error_mismo_orden=np.max(abs(x-y)) if len(x)==len(y)else np.nan,error_ordenado=np.max(abs(a-b)) if len(a)==len(b)else np.nan,positivos_comunes_8=share(1,8),positivos_comunes_5=share(1,5),positivos_comunes_3=share(1,3))
def check():
 d=groups()
 same=[];obs=[];fits=[];guess=[];by={};data={};effects=[];parts=[]
 for area in ('sup','ca1'):
  for j,tag in enumerate(['indices','proporciones']):
   x=d[area,'antes'][j]
   same.append(matching(area+'_'+tag+'_entre_figuras',x,d[area,'base2'][j]))
   same.append(matching(area+'_'+tag+'_pre_post',x,d[area,'tras'][j]))
   same.append(matching(area+'_'+tag+'_WT_post',d[area,'WT'][j],d[area,'tras'][j]))
 for (area,stage),(v,q)in d.items():
  if stage=='base2':continue
  assert np.all((v>=0)&(v<=1)) and np.all((q>=0)&(q<=1))
  cnt=len(v);z=np.sum(v==0);pos=cnt-z;T=v.sum()
  obs.append(dict(area=area,periodo=stage,celdas=cnt,ceros=z,positivas=pos,media=v.mean(),mediana=np.median(v),p_positivas=pos/cnt,
     positiva_media=v[v>0].mean(),suma=T,ratones=len(q),cobertura_raton=q.mean()))
  for tol in (5.0001e-7,1.0001e-6,5.0001e-5):
   m,r=feasible(q,cnt,int(z),tol)
   info=dict(area=area,periodo=stage,tol=tol,n=cnt,ceros=z,opciones=m)
   if m==1:
    n=r[0];o=possible_orders(v,n)
    info.update(orden_publicado=tuple(range(len(q)))in o,permutaciones_contiguas=len(o),ordenes=math.factorial(len(q)),
              fraccion_max=n[:,0].max()/cnt,fraccion_min=n[:,0].min()/cnt)
    if tol<1.e-6:
     by[area,stage]=n
     if info['orden_publicado']:data[area,stage]=[a for a in np.split(v,n[:,0].cumsum()[:-1])]
   fits.append(info)
 for area in ('sup','ca1'):
  a,x=d[area,'base2'];b,y=d[area,'tras']
  assert len(a)>len(b) and len(x)==len(y)
  wh=paired(x,y)
  effects.append(dict(area=area,medida='fraccion_raton',**wh))
  for how in ['antes_tras','WT_antes','WT_tras']:
   i,j=how.split('_');v=d[area,i][0];u=d[area,j][0]
   pa=(v>0).mean();pb=(u>0).mean()
   aa=v[v>0].mean();ab=u[u>0].mean()
   ra=v.mean();rb=u.mean()
   assert np.allclose([ra,rb],[pa*aa,pb*ab])
   exp1=(pb-pa)*(aa+ab)*.5;exp2=(ab-aa)*(pa+pb)*.5
   assert abs(exp1+exp2-rb+ra)<1.e-11
   max0=np.sort(v)[-len(u):].mean()if len(u)<=len(v)else np.nan
   min0=np.sort(v)[:len(u)].mean()if len(u)<=len(v)else np.nan
   change=rb-ra
   parts.append(dict(area=area,contraste=how,delta=change,cobertura=exp1,condicional=exp2,peso_cobertura=exp1/change,
      peso_log=np.log(pb/pa)/np.log(rb/ra),razon=rb/ra,razon_condicional=ab/aa,maxima_recortada=max0,
      minima_recortada=min0,falta=rb-max0,suma_antes=v.sum(),suma_tras=u.sum()))
  for i,t in enumerate((a,b)):
   if i==0:continue
   if (area,'antes')not in by or(area,'tras')not in by:continue
   pre=by[area,'antes'];post=by[area,'tras']
   cross=[]
   for ix in itertools.permutations(range(len(pre))):
    p=post[list(ix)]
    dn=p[:,0]-pre[:,0];da=dn-(p[:,1]-pre[:,1])
    cross.append(dict(misma=ix==tuple(range(len(pre))),mas_total=sum(dn>0),mas_activas=sum(da>0),
                   min_nuevas_distintas=sum(np.maximum(dn,0)),min_positivas_extra=sum(np.maximum(da,0)),
                   min_bajas=sum(np.maximum(-dn,0)),sube_fraccion=sum(y[list(ix)]>x)))
   cross=pd.DataFrame(cross)
   for label,g in [('filas',cross[cross.misma]),('min',cross),('max',cross)]:
    pick=g.min()if label=='min'else g.max()
    guess.append(dict(area=area,orden=label,**pick.drop('misma').to_dict()))
   if (area,'antes')in data and(area,'tras')in data:
    v=data[area,'antes'];u=data[area,'tras']
    for name,fn in [('indice',np.mean),('solo_positivas',lambda z:z[z>0].mean()),('suma',np.sum)]:
     effects.append(dict(area=area,medida='si_contiguas_'+name,**paired(np.array([fn(i)for i in v]),np.array([fn(i)for i in u]))))
 for key,r in [('soporte',obs),('integer',fits),('coinciden',same),('cambios',guess),('efectos',effects),('peso',parts)]:
  if len(r):out(r,'elli_'+key)
 print(pd.DataFrame(obs).round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(fits).query('tol<1.e-6').to_string(index=False),flush=True)
 print(pd.DataFrame(parts).query("contraste=='antes_tras'").round(6).to_string(index=False),flush=True)
 print(pd.DataFrame(effects).round(6).to_string(index=False),flush=True)
 print(pd.DataFrame(guess).to_string(index=False))
 return d,by


if __name__=='__main__':check()
