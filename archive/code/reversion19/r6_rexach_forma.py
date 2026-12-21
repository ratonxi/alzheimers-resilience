from r6_rexach_qc import *
import math,itertools
def singleton(a,b):
 return (a*b).mean(-1)
def dot(a,b,c):
 ma=a.mean(0);mb=b.mean(0);mc=c.mean(0)
 d=singleton(ma-mc,mb-mc)
 e1=singleton(ma-mc,ma-mc);e2=singleton(mb-mc,mb-mc)
 va,vb,vc=[g.var(0,ddof=1).mean()/len(g) for g in [a,b,c]]
 return d,vc,d-vc,e1-va-vc,e2-vb-vc
def centered(u):
 return u-u.mean(axis=1,keepdims=True)
def shapes(a,b,c,seed=71343,B=4999):
 one,two,three,sd1,sd2=dot(a,b,c)
 # Se usa el producto escalar medio de los efectos estimados en dos grupos disjuntos de controles.
 vals=[];rev=[];profile=[]
 for ii in itertools.combinations(range(len(c)),len(c)//2):
  ix=np.isin(np.arange(len(c)),ii)
  x=a.mean(0)-c[ix].mean(0);y=b.mean(0)-c[~ix].mean(0)
  v=a.mean(0)-c[~ix].mean(0);w=b.mean(0)-c[ix].mean(0)
  vals.extend([singleton(x,y),singleton(v,w)])
  rev.extend([np.mean(np.sign(x)*np.sign(y)),np.mean(np.sign(v)*np.sign(w))])
  profile.extend([stats.spearmanr(x,y).statistic,stats.spearmanr(v,w).statistic])
 assert np.isclose(np.mean(vals),three)
 # si n par, los dos órdenes ya aparecen al enumerar todos los subconjuntos
 rng=np.random.default_rng(seed)
 def sample(t):return rng.multinomial(len(t),np.full(len(t),1./len(t)),size=B)
 u,v,w=[sample(t)for t in [a,b,c]]
 m=u@a/len(a);n=v@b/len(b);p=w@c/len(c)
 # Corrección bootstrap por observaciones que proceden de una misma posición original del control.
 distinct=len(c)**2-(w*w).sum(1)
 diag=(w*w)@(c*c).mean(1)
 cov=(len(c)**2*singleton(p,p)-diag)/np.where(distinct>0,distinct,np.nan)
 est=singleton(m,n)-singleton(m+n,p)+cov
 # Comprobación por eliminación real de una persona.
 omitted=[]
 for j,g in enumerate([a,b,c]):
  for i in range(len(g)):
   args=[a,b,c];args[j]=np.delete(g,i,axis=0)
   omitted.append(dot(*args)[2])
 # Diferencia bruta entre las dos enfermedades, sin controles.
 raw=np.vstack([a,b])
 def delta(a,b):
  h=singleton(a-b,a-b)
  return h
 dd=delta(a.mean(0),b.mean(0))
 perm,ex=assign(len(raw),len(a))
 m=perm@raw/len(a);n=(1-perm)@raw/len(b);p0=delta(m,n)
 p=(np.sum(p0>=dd-1e-12)+int(not ex))/(len(perm)+int(not ex))
 return dict(n1=len(a),n2=len(b),n0=len(c),terminos=a.shape[1],producto=one,correccion=two,cruzado=three,norma1=sd1,norma2=sd2,particiones=math.comb(len(c),len(c)//2),
              minimo=min(vals),maximo=max(vals),fraccion=np.mean(np.array(vals)>0.),cambio_signo=np.mean(rev),rho=np.mean(profile),li=np.nanquantile(est,.025),ls=np.nanquantile(est,.975),
              omite_min=min(omitted),omite_max=max(omitted),cuadrado=dd,p_perfiles=p)
def run():
 q,x=load('Rexach');out=[];det=[];compare=[]
 panels={}
 for area in ['INS','M1','V1']:
  d,y,s=frame('Rexach',q,x,area)
  for level,ok in [('todos',np.ones(len(s),bool)),('sin_tres',~s.gen.isin(['SST','NRXN3','VGF'])),('sin_clasificador',s.clasificadores.eq(0)),('abundantes',s.minima.ge(10))]:
   k=s.index[ok];r=y[k].to_numpy()
   for center in [0,1]:
    u=centered(r) if center else r
    for ctrl in ['Pick','PSP']:
     a,b,c=[u[d.dx.eq(t).to_numpy()]for t in ['AD',ctrl,'control']]
     if min(len(a),len(b),len(c))<3:continue
     out.append(dict(region=area,comparador=ctrl,panel=level,centrado=center,**shapes(a,b,c)))
  for name in ['AD','Pick','PSP']:
   m=d.dx.eq(name);ref=d.dx.eq('control')
   delta=y[m].mean()-y[ref].mean()
   det.append(s[['clase','gen']].assign(region=area,grupo=name,orientado=delta,delta=delta*np.sign(s.z),clasificador=s.clasificadores))
  if area=='V1':continue
  panels[area]=d
 for how in ['INS','M1','promedio','cambio']:
  t=panels['INS'];r=panels['M1'];ix=t.index.intersection(r.index)
  m=t.loc[ix].copy()
  assert np.array_equal(m.dx,r.loc[ix,'dx'])
  for c in ['todos','dep','sin_SST','Sst_SST','Sst_VGF','I2-E_VGF','L23-IT_NRXN3']:
   u,v=t.loc[ix,c],r.loc[ix,c]
   m[c]={'INS':u,'M1':v,'promedio':(u+v)/2,'cambio':u-v}[how]
  m['neg_SST']=-m.Sst_SST
  for x1,x0 in [('AD','control'),('Pick','control'),('PSP','control'),('AD','Pick'),('AD','PSP')]:
   d=m[m.dx.isin([x1,x0])]
   if len(d)<6 or d.dx.value_counts().min()<2:continue
   v=ptab(d,d[['todos','sin_SST','neg_SST','Sst_VGF','I2-E_VGF','L23-IT_NRXN3']],x1)
   compare.append(v.assign(estimacion=how,grupo=x1,referencia=x0))
 a,b,h=pd.DataFrame(out),pd.concat(det,ignore_index=True),pd.concat(compare,ignore_index=True)
 a['q']=bh(a.p_perfiles);h['q']=bh(h.p)
 save(a,'r6_rexach_forma');save(b,'r6_rexach_deltas');save(h,'r6_rexach_pareadas')
 print(report(a.query("panel=='todos' and region!='V1'"),'region comparador centrado producto correccion cruzado minimo maximo rho li ls omite_min p_perfiles',5))
 print(report(h.query("estimacion in ['cambio','promedio'] and senal=='todos'"),'estimacion grupo referencia n1 n0 r p',4))
if __name__=='__main__':run()
