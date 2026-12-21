from r6_pan_sea import *
from r6_pan_conjunto import specs
from r6_geo import component,unit
from base import regress
from sea_datos import qnp
import sys
NM=9999
PAIR=[('MTG','DFC',V3),('ITG','STG',HT),('ITG','V1C',HT),('STG','V1C',HT),('MTG','DFC',MULTI)]
DP=['prof0','prof1','prof9']
QUALITY=['ln','rinlocal','balance']
def coredata():
 t=targets().sort_values(['clase','senal']).reset_index(drop=True)
 z={cl:prepare(cl,t.senal.unique())for cl in CLA.values()};ds={}
 for k in [1,2]:
  for a,tech in USES:
   q,c=value(z,a,tech,'I2-E',k);parts=[]
   for cl,u in t.groupby('clase',sort=True):
    e,g=value(z,a,tech,cl,k)
    assert q.index.isin(e.index).all()
    v=g.loc[q.index,u.senal].to_numpy()*np.sign(u.z_geo).to_numpy()[None,:]
    parts.append(v)
   y=pd.DataFrame(np.column_stack(parts),index=q.index,columns=t.index)
   for label,idx in specs(t).items():q[label]=y[idx].mean(axis=1)
   q['abajo']=y.loc[:,t.z_geo.lt(0)].mean(axis=1);q['arriba']=y.loc[:,t.z_geo.gt(0)].mean(axis=1)
   raw=qnp()[a].reindex(q.index)
   q['AT8_n']=np.log2(1+raw.nAT8)
   q['area_ln']=q.tau_r
   q['area_raw']=raw.AT8
   q['area_1']=np.log2(1+raw.AT8)
   q['area_01']=np.log2(.1+raw.AT8)
   q['neuronas']=np.log2(1+raw.NeuN)
   assert np.allclose(q.tau_r,np.log2(.01+raw.AT8),equal_nan=True)
   ds[k,a,tech]=q
 return ds,t,z
def dual(u,v):
 ids=u.index.intersection(v.index)
 return (u.loc[ids]+v.loc[ids])/2,u.loc[ids]-v.loc[ids]
def adjust(d,k,a,x,y):
 cc=[z for z in a if d[z].std()>1.e-10 and z not in [x,y]]
 return cc
def influence(q,x,y,c,W=None):
 X=q[x].to_numpy(float);Y=q[y].to_numpy(float)
 A=np.c_[np.ones(len(X)),st(q[c].to_numpy(float)),X]
 B=np.linalg.pinv(A)
 h=(A*B.T).sum(1)
 coef=B@Y;g=coef[-1];v=B[-1]*(Y-A@coef)/(1.-h)
 out=dict(b=g,loss=v)
 if W is not None:
  o=[]
  for j in range(0,len(W),512):
   w=W[j:j+512]
   M=A.T*w[:,None,:];V=M@A
   est=np.linalg.pinv(V)@(M@Y)[:,:,None]
   cc=est[:,-1,0];cc[np.linalg.matrix_rank(V)<A.shape[1]]=np.nan
   o.append(cc)
  out['boot']=np.concatenate(o)
 return out
def onepair(a,b,t,h,ds):
 A=ds[h,a,t];B=ds[h,b,t];avg,delta=dual(A,B)
 x=join0(avg);y=join0(delta)
 tests=[('area_ln','principal'),('AT8_n','principal'),('area_raw','principal'),('area_1','principal'),('area_01','principal'),('area_ln','edad'),('area_ln','calidad'),('area_ln','placas'),('area_ln','estadio'),('area_ln','lesiones'),('am_r','principal'),('area_ln','ambas'),('AT8_n','calidad')]
 out=[];extra=[];sd=[]
 pair=a+'-'+b
 for raw,m in tests:
  c=DP+['edad','mujer'];d=DP.copy()
  if m=='edad':d+=['edad','mujer']
  if m in ['calidad','ambas','lesiones']:c+=QUALITY;d+=QUALITY
  if m=='estadio':c+=['braak','cerad'];d+=['braak','cerad']
  if m=='lesiones':c+=['late','lewy','microinfartos','arteriolas','caa'];d+=['late','lewy','microinfartos','arteriolas','caa']
  if m in ['placas','ambas']:c+=['am_r'];d+=['am_r']
  c=adjust(x,h,c,raw,'todos');d=adjust(y,h,d,raw,'todos')
  ids=x.dropna(subset=[raw]+c).index.intersection(y.dropna(subset=[raw]+d).index)
  if len(ids)<max(len(c),len(d))+9:continue
  p=x.loc[ids];q=y.loc[ids]
  n=len(ids);kw=dict(par=pair,tec=t,subtipo=h-1,variable=raw,modelo=m)
  for kind,u,s in [('promedio',p,c),('diferencia',q,d)]:
   D,df=component(u,s)
   sx=D@u[raw].to_numpy(float);sy=D@u.todos.to_numpy(float)
   rec=dict(**kw,estimacion=kind,n=n,gl=df,sd_x=np.std(sx,ddof=1),sd_y=np.std(sy,ddof=1),sd_x_bruta=u[raw].std(),sd_y_bruta=u.todos.std(),r=np.corrcoef(sx,sy)[0,1],p10=u[raw].quantile(.10),p90=u[raw].quantile(.90))
   if raw=='area_ln':
    r=D@u.AT8_n.to_numpy(float)
    if np.isfinite(r).all():rec['r_cuenta']=np.corrcoef(sx,r)[0,1]
   sd.append(rec)
  for target in ['todos','sin','abajo','arriba','I2-E','L23-IT','Pvalb','Sst'] if m in ['principal','calidad'] and raw in ['area_ln','AT8_n'] else ['todos']:
   z1=regress(p,raw,target,c);z2=regress(q,raw,target,d)
   nw=NM if m in ['principal','calidad'] and raw in ['area_ln','AT8_n'] and target=='todos' and t!=MULTI else 0
   W=np.random.default_rng(550100).multinomial(n,[1/n]*n,size=nw) if nw else None
   p1=influence(p,raw,target,c,W);p2=influence(q,raw,target,d,W)
   assert np.isclose(p1['b'],z1['b'])and np.isclose(p2['b'],z2['b'])
   dif=z1['b']-z2['b'];v=p1['loss']-p2['loss'];se=np.linalg.norm(v)
   nu=n-max(len(c),len(d))-2
   crit=stats.t.ppf(.975,nu);w=2*stats.t.sf(abs(dif/se),nu)
   rec=dict(**kw,sen=target,n=n,b_e=z1['b'],r_e=z1['r'],p_e=z1['p'],li_e=z1['li'],ls_e=z1['ls'],b_d=z2['b'],r_d=z2['r'],p_d=z2['p'],li_d=z2['li'],ls_d=z2['ls'],dif=dif,se=se,gl=nu,li=dif-crit*se,ls=dif+crit*se,p=w,omite_min=(dif-v).min(),omite_max=(dif-v).max(),B=nw)
   if nw:
    g=p1['boot']-p2['boot'];rec['B_ok']=int(np.isfinite(g).sum());rec['li_b'],rec['ls_b']=np.nanquantile(g,[.025,.975])
   out.append(rec)
 return out,sd
def cross(a,b,t,h,ds):
 out=[]
 ids=ds[h,a,t].index.intersection(ds[h,b,t].index)
 tau=['HIP','MEC','MTG','DFC','STG','V1C','ESOC','CaH']
 for i,j in [(a,b),(b,a)]:
  q=join0(ds[h,i,t].loc[ids].copy());q['pareja']=ds[h,j,t].loc[ids,'area_ln']
  q['global_otra']=q[['AT8_'+k for k in tau if k not in [a,b]]].mean(axis=1)/np.log(2)
  q['pTAU1']=q.pr;q['pTAU2']=q.pg
  q['ratio1']=q.dpr;q['ratio2']=q.dpg
  c=['edad','mujer']+DP
  q=q.dropna(subset=['area_ln','pareja','global_otra']+c)
  for m in ['principal','calidad','estadio']:
   ctrl=c+({'principal':[],'calidad':QUALITY,'estadio':['braak','cerad']}[m])
   ctrl=adjust(q,h,ctrl,'area_ln','todos')
   if len(q)<len(ctrl)+10:continue
   for tar in ['todos','sin','I2-E','L23-IT'] if m=='principal' else ['todos']:
    for var,add in [('area_ln',[]),('pareja',[]),('global_otra',[]),('pareja',['area_ln']),('global_otra',['area_ln']),('area_ln',['pareja']),('area_ln',['global_otra']),('area_ln',['pareja','global_otra']),('pareja',['area_ln','global_otra']),('global_otra',['area_ln','pareja'])]+([(v,['area_ln']) for v in ['pTAU1','pTAU2','ratio1','ratio2']]if i in ['MTG','DFC'] and tar=='todos' else []):
     d=regress(q,var,tar,ctrl+add)
     out.append(dict(par=a+'-'+b,region=i,otra=j,tec=t,subtipo=h-1,modelo=m,sen=tar,variable=var,ajuste='|'.join(add)or'nada',**d))
 return out
def run():
 ds,t,z=coredata();out=[];u=[];w=[]
 for a,b,tech in PAIR:
  for h in [1,2]:
   if (h,a,tech)not in ds or (h,b,tech)not in ds:continue
   q,p=onepair(a,b,tech,h,ds);out+=q;u+=p
   w+=cross(a,b,tech,h,ds)
   print(a,b,tech,h,len(q),flush=True)
 f=pd.DataFrame(out);g=pd.DataFrame(w)
 primary=f.par.isin(['MTG-DFC','ITG-STG'])&f.tec.ne(MULTI)&f.subtipo.eq(0)&f.modelo.eq('principal')&f.variable.isin(['area_ln','AT8_n'])&f.sen.eq('todos')
 assert primary.sum()==4
 f.loc[primary,'holm4']=holm(f.loc[primary,'p']);f['q']=bh(f.p);g['q']=bh(g.p)
 save(f,'r6_pan_pendiente');save(u,'r6_pan_dispersion');save(g,'r6_pan_remota')
 print(report(f[primary],'par variable n b_e li_e ls_e b_d li_d ls_d dif p holm4 li_b ls_b',5))
if __name__=='__main__':run()
