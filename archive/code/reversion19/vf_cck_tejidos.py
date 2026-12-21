from r6_gran_def_prot import *
from r6_gran_def_par import calc2
from vf_comun import save0
from scipy.stats import rankdata
BASE4=['banner','rosmap','BA37','SMTG']
SINGLE='VGF CCK CHGB SCG2 SCG3 PCSK1N SST NPY TAC1 GLB1'.split()
TARGET='VGF_CCK VGF_CHGB VGF_SCG VGF CCK CHGB SCG CCK_SCG VGF_pre CCK_pre CHGB_pre SCG_pre'.split()
def profiles(z):
 q=z[z.columns.intersection(SINGLE)].copy()
 for name,key in [('SCG',G[1:]),('pre',V),('procesa',['CPE','PAM','PCSK1N'])]:
  if set(key)<=set(z):q[name]=z[key].mean(axis=1,skipna=False)
 for a in ['VGF','CCK','CHGB','SCG','SST','TAC1']:
  for b in ['CCK','CHGB','SCG','NPY','PCSK1N','GLB1','pre','procesa']:
   if {a,b}<=set(q)and a!=b:q[a+'_'+b]=q[a]-q[b]
 if set(['VGF','SST','TAC1','NPY','CCK'])<=set(q):
  q['VGF_SST_TAC1_resto']=q[['VGF','SST','TAC1']].mean(axis=1)-q[['NPY','CCK']].mean(axis=1)
 assert np.isfinite(q.values).all()
 return q
def press_test(u,Z,y,z):
 lot=u.lote.to_numpy()
 out=[];ref={}
 for m in ['base','VGF','CCK','VGF_CCK','VGF_CHGB','VGF_SCG','doble','S_y_CCK','todo']:
  fields={'base':[],'doble':['VGF','CCK'],'S_y_CCK':['VGF_SCG','CCK'],'todo':['VGF','CCK','SCG']}.get(m,[m])
  if not set(fields)<=set(z):continue
  W=np.column_stack([Z,z[fields].to_numpy(dtype=float)])
  assert np.linalg.matrix_rank(W)==W.shape[1]
  p,q,dis=calc2(W,y,lot)
  ok=lot[p]==lot[q]
  if m=='base':ap,aq=p[ok],q[ok]
  assert np.array_equal(ap,p[ok])and np.array_equal(aq,q[ok])
  H=np.eye(len(W))-W@np.linalg.pinv(W)
  error=np.mean(np.square(H@y/H.diagonal()))**.5
  r=dis[ok]
  ref[m]=np.sign(np.round(r,11))
  out.append(dict(modelo=m,n=len(y),pares=len(r),lotes=len(np.unique(lot)),correctas=(r>1.e-11).sum(),pct=np.mean(r>0),rmse_fuera=error))
 z0=pd.DataFrame(out)
 for f in ['base','VGF','VGF_SCG']:
  if f in ref:
   z0['gana_'+f]=[(ref[k]>ref[f]).sum() for k in z0.modelo]
   z0['pierde_'+f]=[(ref[k]<ref[f]).sum()for k in z0.modelo]
 return z0
def rank_pair(q,y,idx,name):
 # generador de pares con señal lineal común. Comparar |r| en el mismo ajuste.
 ix=idx.get_indexer(name.split('_'));assert min(ix)>=0
 u=q.T@y/np.linalg.norm(y)
 s=np.sum(q**2,axis=0)
 num=u[ix[0]]-u[ix[1]]
 den=np.linalg.norm(q[:,ix[0]]-q[:,ix[1]])
 r=num/den
 p=pp=px=0
 best=-1.;nm=''
 num1=(u[ix[0]]-u)/np.maximum(np.linalg.norm(q[:,ix[0],None]-q,axis=0),1e-14)
 num2=(u-u[ix[1]])/np.maximum(np.linalg.norm(q-q[:,ix[1],None],axis=0),1e-14)
 for j in range(0,len(idx),128):
  i=np.arange(j,min(j+128,len(idx)))
  norm2=s[i,None]+s[None,:]-2*q[:,i].T@q
  valid=(np.arange(len(idx))[None,:]>i[:,None])&(norm2>1.e-10)
  a=np.where(valid,abs(u[i,None]-u[None,:])/np.sqrt(np.maximum(norm2,1.e-10)),0)
  p+=int(valid.sum());pp+=int((a>abs(r)+1e-8).sum());px+=int((a>=abs(r)-1e-8).sum())
  if a.max()>best:
   k,g=np.unravel_index(np.argmax(a),a.shape)
   nm=idx[i[k]]+'_'+idx[g];best=a[k,g]
 return dict(par=name,n=len(y),m=len(idx),todos=p,r=r,puesto=1+pp,empatados=px-pp,mejor=nm,r_max=best,fijo_num=int(sum(abs(num1)>abs(r)+1e-8))+1,fijo_den=int(sum(abs(num2)>abs(r)+1e-8))+1)
def core():
 contrastes=[];cv=[];ranks0=[];cof=[];mc=[]
 for k in ALL_H+['P2']:
  print(k,flush=True)
  d,z,c,versions=gen(k);lot=k not in UW
  sets=[('primaria',z)]
  if k!='P2':
   for ver in ['previa','dos']:
    v,_=getgenes(k,ver)
    v=v.reset_index(drop=True)
    assert len(v)==len(z)
    sets.append((ver,v))
  for md,x in sets:
   w=profiles(x)
   if len(w.columns)==0:continue
   for label,cc in c.items():
    if md!='primaria'and label!='cel_sin':continue
    for use,adj,region,tar in (p2(d,cc,label) if k=='P2'else [(d,cc,k,'libre')]):
     t=fac(use,w,adj,lot=lot,tar=tar)
     if not t:continue
     a=pd.DataFrame(t)
     v=a.set_index('senal').b
     for a1,a2 in [('VGF','CCK'),('CCK','SCG'),('VGF','CHGB')]:
      n=a1+'_'+a2
      if n in v:assert abs(v[n]-v[a1]+v[a2])<1.e-9
     contrastes.append(a.assign(archivo=k,area=region,modelo=label,version=md,variable=tar))
  if k not in SITES:continue
  u,Z,x,y,H,cc=grams(k)
  w=profiles(x)
  cv.append(press_test(u,Z,y,w).assign(area=k))
  for name in ['VGF_CCK','VGF_CHGB']:
   if name not in w:continue
   r=rank_pair(H@x.values,H@y,x.columns,name)
   ranks0.append(dict(area=k,**r))
  for include in [[],['VGF'],['CCK'],['VGF_SCG'],['VGF','SCG']]:
   if not set(include)<=set(w):continue
   ob=w[[j for j in ['VGF','CCK','CHGB','SCG']if j in w and j not in include]]
   U=np.column_stack([Z,w[include].to_numpy()])
   if np.max(np.diag(U@np.linalg.pinv(U)))>.99:continue
   t0=fac.__globals__['run_matrix'](ob.to_numpy(),y,U)
   cof.append(t0.assign(senal=ob.columns,ajusta=' '.join(include)or'base',area=k))
  if 'VGF_CCK'in w:
   for name in ['VGF_CCK','VGF_CHGB','VGF','VGF_SCG','CCK','CCK_SCG']:
    res=rp.permute(w[name].values,y,Z,u.groupby('lote').indices if lot else None,475871,19999)
    mc.append(dict(area=k,senal=name,**res))
 a=pd.concat(contrastes,ignore_index=True)
 a['q_all']=bh(a.p.fillna(1.))
 t=a.version.eq('primaria')&a.variable.eq('libre')&a.area.isin(BASE4)&a.modelo.eq('cel_sin')
 assert (t&a.senal.isin(TARGET)).sum()==len(TARGET)*len(BASE4)
 a['principal']=t&a.senal.isin(TARGET)
 for names,field in [(['VGF_CCK'],'holm4'),(TARGET,'holm48')]:
  use=t&a.senal.isin(names);a.loc[use,field]=holm(a.loc[use,'p'])
 g=tab('r6_gran_trio_prot')
 old=a[a.version.eq('primaria')&a.senal.isin(['VGF','SCG3','SCG2','VGF_SCG'])].merge(g,on=['area','modelo','variable','senal','version'],validate='1:1')
 assert len(old)>30 and np.allclose(old.b_x,old.b_y,atol=1.e-6)
 p=pd.DataFrame(ranks0)
 for r in p.itertuples():
  tt=a[t & a.area.eq(r.area)&a.senal.eq(r.par)]
  if len(tt):assert abs(tt.r.item()-r.r)<1.e-7
 for nm,obj in [('modelos',a),('rango',p),('pares',pd.concat(cv)),('condicional',pd.concat(cof)),('permutaciones',pd.DataFrame(mc))]:
  save0(obj,R,'cck_tej_'+nm)
 print(a[t&a.senal.isin(['VGF_CCK','VGF_CHGB','VGF','CCK','VGF_SCG'])][['area','senal','n','cambio','r','p','holm4','holm48']].round(5).to_string(index=False))
if __name__=='__main__':core()
