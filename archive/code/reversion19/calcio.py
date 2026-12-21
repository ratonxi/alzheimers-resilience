from base import *
from python_calamine import CalamineWorkbook
from suplementos import excel
from itertools import permutations,product
def data(n):
 p=next(x for x in excel('8651654') if 'MOESM'+str(n)+'_ESM.' in x)
 r=CalamineWorkbook.from_path(str(F/p)).get_sheet_by_index(0).to_python()
 return pd.DataFrame(r[2:]).apply(pd.to_numeric,errors='coerce')
def load3(k=1):
 a=data(5);z=data(7+k).iloc[:,1:4].to_numpy(int)-1
 b=a.iloc[:len(z),1+2*k:3+2*k].to_numpy(float)
 bound=np.c_[np.zeros(len(b)),b]
 lo=np.array([0,.25,4])[z]-bound
 hi=np.array([.25,4,np.inf])[z]-bound
 bad=lo.max(1)>=hi.min(1)
 checks=[]
 assert np.isin(z,[0,1,2]).all() and np.isfinite(b).all()
 for i,m in enumerate([11,10,9]):
  t=data(m).iloc[:,1+2*k:3+2*k].dropna(how='all').to_numpy()
  h=b[z[:,0]==i]
  ll=min(len(h),len(t))
  checks.append(dict(grupo=['WT','APPPS1'][k],total=len(z),articulo=[471,1514][k],imposibles=bad.sum(),nivel=i+1,
      ternas=len(h),cambios_02=np.isfinite(t[:,0]).sum(),cambios_04=np.isfinite(t[:,1]).sum(),
      concuerdan=np.sum(np.isclose(h[:ll],t[:ll],rtol=1.e-6,atol=1.e-8).all(axis=1))))
  if k==1:assert h.shape==t.shape and np.allclose(h,t,rtol=1.e-6,atol=1.e-8)
 if k==1:assert len(z)==1514 and not bad.any()
 return z,b,checks
def tbl(z):
 a=np.zeros((3,3,3),int)
 np.add.at(a,tuple(z.T),1)
 return a
def cmwe(a):
 # Given both adjacent transitions, expected under a first order chain.
 return a.sum(2,keepdims=True)*a.sum(0,keepdims=True)/a.sum((0,2),keepdims=True)
def mix(a,step=40):
 # Flexible stable response probability vector per cell, iid sessions.
 from scipy.optimize import nnls
 pts=np.array([(i,j,step-i-j) for i in range(step+1) for j in range(step-i+1)],float)/step
 U=np.einsum('pi,pj,pk->ijkp',pts,pts,pts).reshape(27,len(pts))
 y=a.ravel()/a.sum()
 # Approximate least-squares fit to the joint distribution.
 w,r=nnls(U,y,maxiter=3000)
 w/=w.sum()
 return (U@w).reshape(a.shape)*a.sum()
def symmetric(a):
 return np.mean(np.stack([a.transpose(x) for x in permutations([0,1,2])]),0)
def lprob(a,cond,alpha=.5):
 t=a.sum(axis=tuple(i for i in [0,1] if i not in cond),keepdims=True)
 return (t-1+alpha)/(t.sum(axis=-1,keepdims=True)-1+3*alpha)
def cv(a,alpha=.5):
 P=a>0
 models={}
 for cond,name in [([], 'ninguna'),([0],'primera'),([1],'segunda'),([0,1],'dos')]:
  u=np.broadcast_to(lprob(a,cond,alpha),a.shape)
  assert u[P].min()>0
  models[name]=-np.average(np.log2(u[P]),weights=a[P])
 return {**models,'ganancia':models['segunda']-models['dos']}
def cont(z,b,g='APPPS1',order='012'):
 rows=[]
 for t in (0,2):
  ix=(z[:,0]==1)&(z[:,1]==t)
  for minc in [0,.5,1,2]:
   f=ix&(abs(b[:,0])>=minc)
   if not f.any():continue
   ret=f&(z[:,2]==1)
   dif=np.abs(b[:,1]);d2=np.abs(b[:,0]);d24=np.abs(b[:,1]-b[:,0])
   r=dict(grupo=g,orden=order,visita=t+1,minimo=minc,n=f.sum(),retorno=ret.sum(),fraccion=ret.sum()/f.sum(),
          mediana_02=np.median(d2[f]),mediana_24=np.median(d24[f]),mediana_04=np.median(dif[f]),
          mediana_04_si=np.median(dif[ret]) if ret.any() else np.nan,menor=(dif[f]<d2[f]).sum(),
          error_mitad=(ret&(dif<=d2*.5)).sum(),error_cuarto=(ret&(dif<=d2*.25)).sum())
   for j,lim in enumerate([.25,.5,1.,2.]):r[['a025','a050','a100','a200'][j]]=int((ret&(dif<=lim)).sum())
   rows.append(r)
 return rows
def model(z,name):
 a=tbl(z)
 m=cmwe(a);s=symmetric(a);w=mix(a)
 out=[]
 for i,j,k in product(range(3),repeat=3):
  n=a[i,j,:].sum();f=a[i,j,k];row=(i,j,k)
  out.append(dict(grupo=name,origen=i+1,visita=j+1,final=k+1,n=n,casos=f,p=f/n if n else np.nan,
      markov=m[row],simetrico=s[row],mezcla=w[row],residuo=f-m[row]))
 rr=[]
 for i,j in product(range(3),repeat=2):
  if i==j:continue
  total=a[i,j].sum()
  alt=a[j,j].sum()
  if not total or not alt:continue
  am=[u[i,j,i]/u[i,j].sum() if u[i,j].sum() else np.nan for u in [m,s,w]]
  rr.append(dict(grupo=name,inicial=i+1,medio=j+1,n_ini=a[i].sum(),n=total,vuelven=a[i,j,i],fraccion=a[i,j,i]/total,
    desde_mismo=alt,tambien=a[j,j,i],base=a[j,j,i]/alt,delta=a[i,j,i]/total-a[j,j,i]/alt,
    markov=am[0],simetrico=am[1],mezcla=am[2]))
 return out,rr
def fields():
 t=data(12);x=[]
 for g,k in enumerate(['WT','APPPS1']):
  for i,s in enumerate([14,7,0]):
   for j in [1,2]:
    a=t.iloc[:,s+g*3+j].dropna().to_numpy()
    z=load3(g)[0];b=z[z[:,0]==i,j]
    x.append(dict(grupo=k,nivel=i+1,semana=2*j,campos=len(a),media=a.mean(),minimo=a.min(),maximo=a.max(),
        ponderado=np.mean(b==i),dentro=(a.min()<=np.mean(b==i)<=a.max())))
 return x
def main():
 qc=[];seq=[];ret=[];errors=[];scores=[]
 for k,nombre in enumerate(['WT_auditoria','APPPS1']):
  z,b,rows=load3(k)
  qc+=rows
  u,r=model(z,nombre);seq+=u;ret+=r
  if k==1:
   vals=np.c_[np.zeros(len(z)),b]
   for o in permutations([0,1,2]):
    q=vals[:,o];label=''.join(map(str,o))
    errors+=cont(z[:,o],q[:,1:]-q[:,0,None],nombre,label)
    t=tbl(z[:,o])
    for alp in [.1,.5,1.,2.]:
     scores.append(dict(grupo=nombre,orden=label,suavizado=alp,tv_markov=np.abs(t-cmwe(t)).sum()/(2*t.sum()),
                        tv_sim=np.abs(t-symmetric(t)).sum()/(2*t.sum()),tv_estable=np.abs(t-mix(t)).sum()/(2*t.sum()),**cv(t,alp)))
 for lst,lab in [(qc,'control'),(seq,'ternas'),(ret,'retorno'),(errors,'continuo'),(scores,'prediccion'),(fields(),'campos')]:
  save(lst,'calcio_'+lab)
 print(report(pd.DataFrame(ret).query("grupo=='APPPS1'"),'inicial medio n vuelven fraccion desde_mismo tambien base markov simetrico mezcla'))
 print(report(pd.DataFrame(errors).query("orden=='012' and minimo==0")))
 print(report(pd.DataFrame(scores).query("orden=='012' and suavizado==.5")))
if __name__=='__main__':main()
