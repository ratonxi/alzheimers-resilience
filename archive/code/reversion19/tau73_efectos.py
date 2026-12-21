"""Conditional estimates by cell, with timing and classification alternatives kept apart.
Do not treat responses, or cells from shared source material, as independent biological donors."""
from tau73_primero import *
from functools import lru_cache
import math
H='HMW Tau 10nM';HC='HMW HT7 10nM'
L='LMW Tau 10nM';LC='LMW HT7 10nM'
control='Control'
order=[H,HC,L,LC]
@lru_cache(None)
def weights(a,b):
 n=a+b
 if math.comb(n,a)>760000:return None
 w=np.zeros((math.comb(n,a),n),dtype=np.int8)
 m=np.array(list(itertools.combinations(range(n),a)),dtype='int16')
 w[np.arange(len(w))[:,None],m]=1
 return w
def comp(y,tag,ref,calc=True):
 x=np.asarray(y[tag],float);z=np.asarray(y[ref],float)
 a,b=len(x),len(z);u=np.r_[x,z]
 d=x.mean()-z.mean()
 rng=np.random.default_rng(1284)
 dist=x[rng.integers(0,a,(19999,a))].mean(1)-z[rng.integers(0,b,(19999,b))].mean(1)
 lo,hi=np.quantile(dist,[.025,.975])
 q=np.r_[[(np.delete(x,j).mean()-z.mean())for j in range(a)],[(x.mean()-np.delete(z,j).mean())for j in range(b)]]
 v=x.var(ddof=1)/a;w=z.var(ddof=1)/b
 if v+w==0:t=p=p0=np.nan
 else:
  df=(v+w)**2/(v**2/(a-1)+w**2/(b-1));t=d/np.sqrt(v+w);p=2*stats.t.sf(abs(t),df)
  va=((a-1)*x.var(ddof=1)+(b-1)*z.var(ddof=1))/(a+b-2);p0=2*stats.t.sf(abs(d)/np.sqrt(va*(1/a+1/b)),a+b-2)
 pc=pr=rank=np.nan
 if calc:
  A=weights(a,b)
  if A is not None:
   m=A@u;s=m/a-(u.sum()-m)/b
   assert abs(s[0]-d)<1.e-10
   pc=exact(s);r=stats.rankdata(u)
   ref_rank=(a+b+1)*a/2
   ranks=A@r
   rank=ranks[0]
   pr=exact(ranks-ref_rank)
 return dict(n1=a,n0=b,m1=x.mean(),m0=z.mean(),d=d,li=lo,ls=hi,
      min_loo=q.min(),max_loo=q.max(),p_t=p0,p_welch=p,p_ex=pc,rango=rank,p_rango=pr)
def four(y,g):
 xs=[y[g==k]for k in order];a=np.array([len(q)for q in xs])
 effect=np.array([1.,-1.,-1.,1.]);m=np.array([q.mean() for q in xs]);d=m@effect
 v=np.array([q.var(ddof=1) for q in xs])
 var=np.sum(v*(a-1))/(a.sum()-4)*np.sum(1/a);se=np.sqrt(var)
 r=v/a
 if var>0:
  f=d*d/var;p=stats.f.sf(f,1,a.sum()-4);wv=np.sqrt(r.sum())
  df=r.sum()**2/((r**2)/(a-1)).sum()
  pw=2*stats.t.sf(abs(d)/wv,df)
 else:f=p=pw=np.nan
 rng=np.random.default_rng(5545);reps=19999
 bdist=np.zeros(reps);loo=[]
 for v,t in zip(xs,effect,strict=True):
  bdist+=v[rng.integers(0,len(v),(reps,len(v)))].mean(1)*t
  loo+=list(d-t*(v-v.mean())/(len(v)-1))
 li,ls=np.quantile(bdist,[.025,.975])
 return dict(H=m[0],HC=m[1],L=m[2],LC=m[3],H_menos_HC=m[0]-m[1],L_menos_LC=m[2]-m[3],d=d,li=li,ls=ls,F=f,df=a.sum()-4,p_F=p,p_Welch=pw,min_sin_una=min(loo),max_sin_una=max(loo))
def mixed(y,g):
 # Repeated observations, within-cell tests for interaction across current by condition, 5B.
 n,k=y.shape
 lev=np.unique(g)
 w=y-y.mean(1,keepdims=True)
 u=np.zeros_like(w)
 for mask in [g==j for j in lev]:u[mask]=w[mask].mean(0)
 error=((w-u)**2).sum()
 interaction=((u-w.mean(0))**2).sum()
 d1=(len(lev)-1)*(k-1);d2=(n-len(lev))*(k-1)
 f=(interaction/d1)/(error/d2)
 return dict(F=f,df1=d1,df2=d2,p=stats.f.sf(f,d1,d2),p_limite=stats.f.sf(f,d1/(k-1),d2/(k-1)))
def metrics(t):
 a=t[:,0].astype(float);b=t[:,1].astype(float);e=t[:,2]
 w=(a+b)==0
 s1=w&(e==1);s2=w&(e==2)
 # Sensitivity only, not a reconstruction of spike timing.
 return dict(individual=a,rafaga=b,eventos=a+b,con_evento=(~w).astype(float),con_rafaga=(b>0).astype(float),
  primer_silencio=(e==0).astype(float),primer_unico=(e==1).astype(float),primer_rafaga=(e==2).astype(float),inicial=(e>0).astype(float),
  individual_min=a+s1,rafaga_min=b+s2,eventos_min=a+b+s1+s2,
  discordante=s1.astype(float),discordante_b=s2.astype(float))
def summaries():
 for fig in sets:
  g,v,k=load_5(fig)
  yield fig,g,metrics(v)
def names(fig):
 if fig=='5B':return [(H,control),(H,'HMW Tau 1nM'),(H,'HMW Tau 0.1nM')]
 if fig=='5E':return [(H,HC),(H,L),(L,LC)]
 if fig=='S7A':return [(H,'intra injection control PBS 0nM'),(H,'intra solute control NoAddition 0nM')]
 if fig=='S6':return [('CT LMW 10nM','CT HT7')]
 return [('2 uM Sf9','2 uM GAPDH'),('2 uM Ecoli','2 uM GAPDH'),('2 uM Sf9','2 uM Ecoli')]
def main():
 rows=[];fs=[];r=[];a=[];d=[];ec=[];dates=[]
 for fig,g,c in summaries():
  for k,y in c.items():
   if fig=='5B':a.append(dict(medida=k,**mixed(y.mean(1),g)))
   step=y[:,:,4]
   for tag in np.unique(g):
    x=step[g==tag];u=x.mean(1)
    r.append(dict(figura=fig,medida=k,grupo=tag,celdas=len(x),suma=x.sum(),n=x.size,media=u.mean(),sd=u.std(ddof=1),
      nunca=(u==0).sum(),cada_vez=np.all(x>0,axis=1).sum(),primer_estimulo=x[:,0].mean(),ultima=x[:,-1].mean(),positiva_primera=(x[:,0]>0).sum()))
    for j in range(7):
     dates.append(dict(figura=fig,medida=k,grupo=tag,serie=j+1,celdas=len(x),media=x[:,j].mean(),sd=x[:,j].std(ddof=1)))
   f=step[:,:2].mean(1);l=step[:,-2:].mean(1)
   scope=dict(promedio=step.mean(1),primera=step[:,0],primeras=f,ultimas=l,cambio=l-f,positivas=y[:,:,1:].mean((1,2)))
   for what,vals in scope.items():
    if fig=='5E':fs.append(dict(medida=k,tiempo=what,**four(vals,g)))
    for tag,ref in names(fig):
     if what!='promedio' and (k not in ('individual','rafaga','inicial','primer_rafaga','individual_min','eventos') or fig not in ('5B','5E')):continue
     one=g==tag;zero=g==ref
     info=comp(vals,one,zero,calc=(what=='promedio'and k in ('individual','rafaga','inicial','primer_rafaga','individual_min','eventos','primer_silencio')and tag==H))
     rows.append(dict(figura=fig,grupo1=tag,grupo0=ref,medida=k,tiempo=what,**info))
  for tag,ref in names(fig):
   u=c['individual'][:,:,4].mean(1);m=c['discordante'][:,:,4].mean(1)
   da=u[g==tag].mean()-u[g==ref].mean()
   p=m[g==tag].mean();q=m[g==ref].mean()
   cross=-da/(p-q) if p!=q else np.nan
   d.append(dict(figura=fig,grupo1=tag,grupo0=ref,original=da,discordantes_1=p,discordantes_0=q,umbral_comun=cross,
      ambos_corregidos=da+p-q,limite_bajo=da-q,limite_alto=da+p))
   first=c['primer_rafaga'][:,:,4]
   for u,desc in [(first[:,0],'primera'),(first.max(1),'alguna'),(c['inicial'][:,:,4].max(1),'algun_evento')]:
    a1=int(sum(u[g==tag]));a0=int(sum(u[g==ref]));n1=int(sum(g==tag));n0=int(sum(g==ref))
    ec.append(dict(figura=fig,grupo1=tag,grupo0=ref,tiempo=desc,x1=a1,x0=a0,n1=n1,n0=n0,p=stats.fisher_exact([[a1,n1-a1],[a0,n0-a0]]).pvalue))
  print('Calculado',fig,flush=True)
 x=pd.DataFrame(rows);x['holm_t']=x.groupby(['figura','tiempo']).p_t.transform(lambda p:pd.Series(holm(p.dropna()),index=p.dropna().index).reindex(p.index))
 w=pd.DataFrame(fs);w['holm_F']=w.groupby('tiempo').p_F.transform(lambda p:pd.Series(holm(p.dropna()),index=p.dropna().index).reindex(p.index))
 for q,k in [(x,'grupos5'),(r,'medias5'),(w,'factorial5'),(a,'repetida5'),(ec,'presencia5'),(d,'sensibilidad5'),(dates,'tiempo5')]:out(q,k)
 print(pd.DataFrame(a).iloc[:3].round(5).to_string(index=False))
 print(w.query("tiempo=='promedio'")[['medida','H','HC','L','LC','d','li','ls','F','p_F','p_Welch','holm_F']].round(6).to_string(index=False))
 print(x.query("tiempo=='promedio' and grupo0 in ['Control','HMW HT7 10nM'] and medida in ['individual','rafaga','inicial','individual_min']")[['grupo0','medida','m1','m0','d','li','ls','p_t','p_ex','rango','p_rango']].round(5).to_string(index=False))
if __name__=='__main__':main()
