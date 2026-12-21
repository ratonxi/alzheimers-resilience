"""Exploratory CPFE movement and interval controls. Check the original analysis word for word."""
from c74_replica import *
from c74_enlace_conducta import test,ranks,perms
from c74_conducta import behavior
def speed(z,a,b,period=.5):
 t=z['bt'];xy=z['xy']
 grid=np.arange(a,b,period)
 ix=np.searchsorted(t,grid)
 distance=np.linalg.norm(np.diff(xy[ix],axis=0),axis=1)
 dt=np.diff(t[ix])
 assert np.min(dt)>.5*period and np.max(dt)<1.5*period
 velocity=np.r_[distance/period,np.nan].reshape(b-a,-1)
 f=np.isfinite(velocity)
 sp=np.nansum(velocity,axis=1)/np.maximum(1,f.sum(1))
 states=np.digitize(sp,[.5,2,5,10])
 feat=np.column_stack([np.log1p(sp),np.sqrt(sp),np.minimum(35,sp),np.eye(5)[states],1-f.mean(1)])
 assert np.isfinite(feat).all()
 return np.nanmean(velocity),feat
def compute(m,g,ids,begin,end,parts=False):
 t=[one(z,i,begin,end)for z,i in zip(g,ids,strict=True)]
 rows=[]
 S=[[speed(z,begin,end,d)for z in g]for d in [.5,1]]
 v=[v[0]for v in S[0]]
 w=[v[0]for v in S[1]]
 A,B=[behavior(z,begin,end)for z in g]
 assert np.allclose(v,[A['rapidez05'],B['rapidez05']])
 for h,k in enumerate(['inicial','medio_seg','un_seg','ambos']):
  other=[dict(item,x=dict(item['x']))for item in t]
  for j,bins in enumerate(other):
   if h:
    q=[bins['x']['x']]+[s[j][1] for l,s in enumerate(S) if h&(1<<l)]
    bins['x']['x']=np.column_stack(q)
  config=[('todo',np.ones(end-begin,bool))]
  if parts and h in (0,3):
   for name,width in [('paridad',1),('bloques',30)]:
    config.extend((name+str(k),np.arange(end-begin)//width%2==k)for k in range(2))
  for sel,ii in config:
   copy0=[dict(z,counts=z['counts'][ii],x=dict(z['x'],x=z['x']['x'][ii]))for z in other]
   a,_=experiment(m,copy0,['1','3'])
   rows.append(dict(**a[0],ini=begin,fin=end,mov=k,corte=sel,a_v=v[0],b_v=v[1],dv=v[1]-v[0],dv1=w[1]-w[0],a_f=A['inmovil'],b_f=B['inmovil'],df=B['inmovil']-A['inmovil'],
        a_datos=A['sin_xy'],b_datos=B['sin_xy'],dcam=B['sin_xy']-A['sin_xy'],
        eventos_a=copy0[0]['counts'].sum(),eventos_b=copy0[1]['counts'].sum()))
 return rows
def joined(a):
 b=private_read('cpfe_conducta').query("ventana=='total'")
 t=a.merge(b[['animal','d_inmovil','d_rapidez05','a_rapidez05','b_rapidez05','d_sin_xy','d_rapidez']],on='animal',validate='many_to_one')
 t['estrato']=t.grupo+'_'+t.cond
 return t
def score(t,k,adj=None,full=False,seed=740818):
 t=t[np.isfinite(t.r+t[k])]
 n=len(t)
 if n<6:return dict(n_animales=n)
 x=t.r.to_numpy();y=t[k].to_numpy();g=t.estrato.to_numpy()
 extra=t[adj].to_numpy()if adj else None
 a,b=ranks(x,y,g,extra)
 d=dict(n_animales=n,rho=a@b,ratones_50=sum(t.ambos>=50),media_r=t.r.mean())
 if full and np.isfinite(d['rho']):
  if not adj:
   N,p,exact=perms(a,b,g,seed);d.update(p=p,permutaciones=N,exacta=exact)
  loo=[]
  for j in range(len(t)):
   i=np.arange(n)!=j
   u,v=ranks(x[i],y[i],g[i],extra[i]if adj else None)
   loo.append(u@v)
  d.update(sin_uno_min=min(loo),sin_uno_max=max(loo))
 return d
def summarize(a):
 q=joined(a);r=[];rel=[]
 ref=q.query("ini==5 and fin==245 and mov=='inicial'and corte=='todo'").sort_values('animal')
 std=private_read('replica_CPFE').query("variante=='principal'and seleccion=='todos'and estado=='completa'").sort_values('animal')
 assert len(ref)==len(std)==25 and np.allclose(ref.r,std.r,atol=1.e-10)and np.array_equal(ref.ambos,std.ambos)
 wide=set(q[q.fin==295].animal)
 assert len(wide)==24
 for (ini,fin,mov,corte),v in q.groupby(['ini','fin','mov','corte']):
  key=dict(ini=ini,fin=fin,mov=mov,corte=corte)
  specs=[('d_rapidez05',None),('d_inmovil',None),('df',None),('dv',None),('dv1',None),('d_inmovil','d_rapidez05'),('d_rapidez05','d_inmovil')]
  full=ini==5 and fin in [245,295]and corte=='todo'
  if full:
   specs+= [(j,None)for j in ['a_rapidez05','b_rapidez05','d_sin_xy','d_rapidez','a_datos','b_datos','eventos_a','eventos_b','a_f','b_f','n','ambos']]
   specs+= [('d_rapidez05',j)for j in ['ambos','d_sin_xy','a_rapidez05','b_rapidez05','eventos_b','n']]
  for name,k in [('todos',v),('mismos24',v[v.animal.isin(wide)]),('50pares',v[v.ambos>=50])]:
   if name!='todos'and not full:continue
   for var,adj in specs:
    if name!='todos'and var not in ('d_rapidez05','d_inmovil'):continue
    do=full and mov in('inicial','ambos')and name=='todos'and var in ('d_rapidez05','d_inmovil')
    r.append(dict(**key,muestra=name,variable=var,ajuste=adj or'ninguno',**score(k,var,adj,do)))
  def reliability(t,name):
   u=t[['animal','r']].rename(columns={'r':'otra'}).merge(v,on='animal',validate='one_to_one').dropna(subset=['r','otra'])
   if len(u)>5:
    rel.append(dict(**key,frente=name,**score(u,'otra'),rho_simple=stats.spearmanr(u.r,u.otra).statistic,
          media_abs=np.mean(abs(u.r-u.otra)),mediana_abs=np.median(abs(u.r-u.otra)),acuerdo_signo=np.mean(np.sign(u.r)==np.sign(u.otra))))
  reliability(ref,'inicial')
  if corte.endswith('1'):
   t=q[(q.ini==ini)&(q.fin==fin)&(q.mov==mov)&(q.corte==corte[:-1]+'0')]
   reliability(t,'mitades')
 t=pd.DataFrame(r);t.loc[t.p.notna(),'holm']=holm(t.loc[t.p.notna(),'p'])
 out(t,'movimiento_cpfe');out(pd.DataFrame(rel),'movimiento_fiabilidad')
 print(t.query("ini==5 and fin in (245,295)and mov in ('inicial','ambos')and muestra=='todos'and corte=='todo'and variable in ('d_rapidez05','d_inmovil') and ajuste in ('ninguno','d_rapidez05','d_inmovil')")[['fin','mov','ajuste','n_animales','variable','rho','sin_uno_min','sin_uno_max','p','holm']].round(5).to_string(index=False),flush=True)
def run():
 rows=[]
 for m,g,ids in groups('CPFE'):
  for a,b in [(5,245),(5,295),(25,265),(55,295),(5,125),(125,245),(175,295),(245,295)]:
   if not all(z['t'][-1]>=b for z in g):continue
   rows+=compute(m,g,ids,a,b,a==5 and b==245)
  print('CPFE',m['animal']+1,flush=True)
 a=pd.DataFrame(rows);private(a,'mov_cpfe')
 summarize(a)
if __name__=='__main__':run()
