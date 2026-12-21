from r6_cel_cruce import *
from esfera_pares import Cubo,count,check
import time,os
TARGETS=[('RSRP1','LONP1'),('FBXW7','DDIT3'),('CAP2','DDIT3')]
MARGIN=[0,1,5,10,20]
EPS=1.e-10
def start():
 idx,raw,xx,ec=all0()
 target=[('BA9','si_9'),('BA9','qc_-1'),('STG','mediana')]
 ln=[];good=[]
 for k in target:
  a,b,*_=raw[k]
  ln.append(np.log2(a.clip(1))-np.log2(b.clip(1)))
  good.append((a>0)&(b>0))
 v=np.vstack([good[0]&good[1],np.ones_like(ec[MS[0]],bool),good[2]])
 ds=[[ln[0],ln[1]],[ec[m]for m in MS],[ln[2]]]
 mask=v.all(axis=0)
 return idx,v,ds,mask
def block(ds,ii,jj,valid=None):
 n=len(ii);z=np.empty((n,28),float)
 sel=0
 for group in ds:
  lo=hi=group[0][:,ii]-group[0][:,jj]
  for w in group[1:]:
   sub=w[:,ii]-w[:,jj]
   lo=np.minimum(lo,sub);hi=np.maximum(hi,sub)
  z[:,sel:sel+len(lo)]=np.where(lo>EPS,lo,np.minimum(hi,0.)*(hi< -EPS)).T
  sel+=len(lo)
 assert sel==28
 if valid is not None:z[~(valid[:,ii]&valid[:,jj]).T]=0.
 return z
def parts(keep,step,broken=False):
 for i in range(0,len(keep),step):
  a=keep[i:i+step]
  b=keep[i:]if not broken else keep
  l,r=np.nonzero(a[:,None]<b[None,:])
  yield a[l],b[r]
def partial(idx,v,ds,mask):
 # Estos genes son positivos en 27 ocasiones. Con una máscara de observaciones común
 # tienen opción solo frente al grupo completo o a genes con la misma máscara.
 partial=(v.sum(axis=0)==27)
 yes=np.flatnonzero(mask);num=0;ext=[];errs=[]
 bits=2**np.arange(28,dtype=np.uint32)
 for k in range(28):
  cand=np.flatnonzero(partial&~v[k])
  for i in range(0,len(cand),14):
   a=cand[i:i+14];b=np.r_[cand[i:],yes]
   ii,jj=np.indices((len(a),len(b)))
   z=ii<=jj
   sel=(jj>=len(cand)-i)|(z&(ii<jj))
   ai=a[ii[sel]];bi=b[jj[sel]]
   d=block(ds,ai,bi,v)
   num+=len(d)
   hit=(d!=0).sum(axis=1)>=27
   if not hit.any():continue
   w=(d[hit]>0).astype(np.uint32)@bits
   errs.extend([w,w|bits[k]])
   good=np.where(((d>0).sum(axis=1)>=27)|((d<0).sum(axis=1)>=27))[0]
   ext.extend([(idx[ai[l]],idx[bi[l]])for l in good])
 s1=np.bincount(np.where(~v[:,partial])[0],minlength=28)
 assert num==sum(int(k)*(len(yes)+(int(k)-1)/2)for k in s1)
 er=np.unique(np.concatenate(errs).astype(np.uint32))
 print('ausencias',num,len(ext),len(er),flush=True)
 return num,ext,er
def workspace(idx,v,ds,mask):
 n=int(mask.sum());assert n==5780
 grids=[Cubo()for _ in MARGIN]
 margin=-np.log2(1.-np.array(MARGIN)/100.)+EPS
 bits=2**np.arange(28,dtype=np.uint32)
 counted=np.zeros((len(MARGIN),29),np.int64)
 rows=[];best=[];prev=time.time()
 done=0
 # Se prueban las dos orientaciones. En cada observación se exige el peor de sus métodos.
 for ai,bi in parts(np.flatnonzero(mask),20):
  d=block(ds,ai,bi)
  done+=len(ai)
  if not len(d):continue
  if done//3000000!=(done-len(ai))//3000000:print(done,round(time.time()-prev,1),flush=True)
  possible=np.ones(len(d),bool);sel=np.arange(len(d))
  for j,m in enumerate(margin):
   pos=d>m;neg=d< -m
   pp=pos.sum(axis=1);nn=neg.sum(axis=1)
   level=np.maximum(pp,nn)
   counted[j]+=np.bincount(level,minlength=29)
   if j==0:
    for r in np.flatnonzero(level>=24):
     i,k=(bi[r],ai[r])if pp[r]>nn[r]else(ai[r],bi[r])
     vals=d[r]*np.sign(pp[r]-nn[r])
     q=dict(menor=idx[i],mayor=idx[k],peor_media=np.mean(vals),mediana=np.median(vals))
     for z,mt in zip(MARGIN,margin):q['c'+str(z)]=int((vals>mt).sum())
     for top in range(24,29):q['piso'+str(top)]=100*(1.-2**(-np.sort(vals)[28-top]))
     rows.append(q)
   available=(pp+nn)>=24
   if not available.any():continue
   plus=pos[available].astype(np.uint32)@bits;minus=neg[available].astype(np.uint32)@bits
   void=np.uint32((1<<28)-1)^(plus|minus)
   grids[j].insert(plus,void,(28-pp-nn)[available])
 # Los mejores márgenes para cada nivel están entre los individuos con al menos 24 aciertos si hay margen positivo.
 assert (counted.sum(axis=1)==n*(n-1)//2).all()
 print('márgenes',counted[:,-5:],flush=True)
 r=pd.DataFrame(rows)
 for top in range(24,29):
  col='piso'+str(top)
  r['orden'+str(top)]=r[col].rank(method='min',ascending=False).astype(int)
 save(r.sort_values(['c0','piso27'],ascending=False),'r6_margen_pares')
 return grids,counted,r
def final():
 check()
 idx,v,ds,mask=start()
 grids,observed,r=workspace(idx,v,ds,mask)
 dist=[]
 for j,g in enumerate(grids):
  g.cumulative()
  for k in range(5):
   u=g.states[k]
   l=count(u);p=l/(1<<28)
   obs=observed[j,28-k:].sum()
   assert (int(u[0])&1)==int(obs>0)
   dist.append(dict(margen=MARGIN[j],minimo=28-k,observados=obs,total=1<<28,nulos=l,fraccion=p))
   if j==0 and k<=1:
    ctrl=tab('r6_cocientes_cuenta').set_index('metodo').loc['tasa_2']
    assert l==ctrl['nulos28' if k==0 else'nulos27_ambos']
  print('cubo',MARGIN[j],count(g.states[1]),flush=True)
 ss=pd.DataFrame(dist)
 union=np.zeros_like(grids[0].states[0])
 ss['p_25']=1.
 for lim in sorted(ss.nulos.unique()):
  ixs=np.flatnonzero(ss.nulos==lim)
  for ij in ixs:
   j,k=divmod(ij,5);union|=grids[j].states[k]
  ss.loc[ss.nulos==lim,'p_25']=count(union)/(1<<28)
 ss['p_25']=np.where(ss.observados>0,ss.p_25,1.)
 assert (ss.fraccion<=ss.p_25).all()
 save(ss,'r6_margen_exacto')
 print(ss[ss.observados>0].nsmallest(6,'p_25').to_string(index=False),flush=True)
 num,ext,er=partial(idx,v,ds,mask)
 assert not ext
 g=Cubo()
 g.states[0]=grids[0].states[1]
 g.mark(0,er);g.mark(0,er^np.uint32(g.last))
 tot=count(g.states[0]);ctrl=tab('r6_cocientes_cuenta').set_index('metodo').loc['tasa_2']
 assert tot==ctrl.nulos27 and set(map(tuple,r.loc[r.c0.ge(27),['menor','mayor']].values))==set(TARGETS)
 save(pd.DataFrame([dict(completos=mask.sum(),faltantes_uno=(v.sum(axis=0)==27).sum(),oportunidades_incompletas=num,extremos_incompletos=len(ext),nulos=tot,nulos_completos=count(grids[0].states[1]),orientaciones=2,controles=210)]),'r6_margen_valida')
 print('mismo resultado en la comprobación independiente',tot,flush=True)
if __name__=='__main__':final()
