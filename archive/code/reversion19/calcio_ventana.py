"""Conditional identification from two aggregate moments of a count in a window.
All constraints below are mathematical implications for population moments,
not significance tests for the experiment.
"""
from auditar_calcio import *
from scipy.optimize import brentq,linprog
def atom(mu,s,lo=0.):
 # Upper atom B and share w in a distribution on lo,B with mean mu and zero prob s.
 assert lo>=0 and lo<mu and np.exp(-lo)>s>np.exp(-mu)
 def val(B):
  w=(mu-lo)/(B-lo)
  return (1-w)*np.exp(-lo)+w*np.exp(-B)-s
 B=brentq(val,mu,2*(mu-lo)*np.exp(-lo)/(np.exp(-lo)-s)+lo,xtol=1.e-13)
 w=(mu-lo)/(B-lo)
 assert abs(w*B+(1.-w)*lo-mu)<1.e-10
 assert abs(w*np.exp(-B)+(1.-w)*np.exp(-lo)-s)<1.e-10
 return B,w
def moments(mu,s,c):
 # Endpoints for E[e^(-c lambda)] with mu=E[lambda], s=E[e^(-lambda)].
 b,w=atom(mu,s)
 x=s**c
 y=1-w*(-np.expm1(-b*c))
 return min(x,y),max(x,y)
def censor(z,p):
 # If pre-events are retained from post independently at rate p with 0<p<1:
 # Probability of at least one retained event, conditional on a positive latent count.
 n=int(np.floor(z))
 assert n>=1
 return 1-((1-p)**n)*(1-p*(z-n))
def weak(m0,a0,m1,a1):
 if m1<m0:return weak(m1,a1,m0,a0)
 c=m1/m0
 r=a1*censor(m1/a1,1/c)
 return dict(lim_reten=a1/c,max_reten=r,act_menor=a0,exceso_act=max(0.,a1-c*a0),viola_ret=max(0.,a1/c-a0,a0-r),ajuste_ret=max(0.,a1/c-a0,a0-r))
def excess(s,t,c):
 if c<1:return excess(t,s,1./c)
 if t>=s**c:return 0.
 # Sharp for zero probabilities alone. A necessary bound after specifying their means.
 return brentq(lambda d: (1-d)*((s-d)/(1-d))**c-t,0,s)
def run0(f0,f1,a0,a1):
 s0=1-a0;s1=1-a1;m0=f0*3;m1=f1*3;c=f1/f0
 if min(s0-np.exp(-m0),s1-np.exp(-m1))<=0:return None
 b0,w0=atom(m0,s0);b1,w1=atom(m1,s1)
 t,d=moments(m0,s0,c)
 tn,dn=moments(m1,s1,1/c)
 assert (s1>=t-1.e-10 and s1<=d+1.e-10)==(s0>=tn-1.e-10 and s0<=dn+1.e-10)
 diff=max(0.,t-s1,s1-d)
 l0=min(.01,-np.log(s0)/3)
 l1=min(.01,-np.log(s1)/3)
 h0,v0=atom(m0,s0,l0)
 h1,v1=atom(m1,s1,l1)
 return dict(f0=f0,f1=f1,a0=a0,a1=a1,ganancia=c,crece_a=a1/a0,ganancia_condicional=c*a0/a1,hom0=np.exp(-m0),hom1=np.exp(-m1),
   m0=m0,m1=m1,s0=s0,s1=s1,s1_min=t,s1_max=d,a1_min=1-d,a1_max=1-t,brecha=diff,incumple=int(diff>1.e-12),
   exceso_min=excess(s0,s1,c),ganancia_limite=np.log(s1)/np.log(s0),max_ceros0=1-w0,max_ceros1=1-w1,rapida0=b0,rapida1=b1,
   lenta0=l0,alta0=h0,porcion0=v0,lenta1=l1,alta1=h1,porcion1=v1,**weak(m0,a0,m1,a1))
def combos(q):
 for label in TARGET:
  x,y=q[label]
  rr=[];omit=[];pairs=[]
  av=run0(*x.mean(0),*y.mean(0))
  assert av is not None
  for i,j in product(range(4),repeat=2):
   row=run0(*x[i],*y[j])
   if row is not None:pairs.append(dict(i=i,j=j,**row))
   z=run0(*np.delete(x,i,axis=0).mean(0),*np.delete(y,j,axis=0).mean(0))
   if z is not None:omit.append(z)
  rmap={(v['i'],v['j']):v for v in pairs}
  for p in permutations(range(4)):
   v=[rmap.get((i,k)) for i,k in enumerate(p)]
   if None in v:continue
   t=pd.DataFrame(v)
   rr.append(dict(incumplen=t.incumple.sum(),brecha=t.brecha.mean(),peor=t.brecha.max(),minimo_exceso=t.exceso_min.mean(),
    ret_incompatible=(t.viola_ret>1.e-11).sum(),ret_exceso=t.exceso_act.mean(),ret_dist=t.viola_ret.mean(),cociente_cond_min=t.ganancia_condicional.min(),cociente_cond_max=t.ganancia_condicional.max()))
  assert len(rr)>0 and len(omit)>0
  for kind,vals in [('grupo',pd.DataFrame([av])),('extremos',pd.DataFrame(rr)),('omitir',pd.DataFrame(omit))]:
   for k,v in vals.items():
    yield dict(grupo=label,analisis=kind,metrica=k,n=len(v),orden=v.iloc[0] if kind!='omitir' else np.nan,minimo=v.min(),maximo=v.max(),media=v.mean())
def examples(q):
 a=[]
 for nm in TARGET:
  x,y=q[nm]
  z=run0(*x.mean(0),*y.mean(0))
  a.append({'grupo':nm,**z})
 return pd.DataFrame(a)
def perturbs(q):
 rows=[]
 for nm in TARGET:
  f,a=q[nm]
  for uncertain in [5.e-9,5.e-5,.0005,.005,.01,.025]:
   h=np.r_[f.mean(0),a.mean(0)]
   dev=np.r_[uncertain,uncertain,max(.0005,uncertain),max(.0005,uncertain)]
   rows0=[run0(*(h+dev*np.array(t))) for t in product([-1,1],repeat=4)]
   df=pd.DataFrame(rows0)
   rows.append(dict(grupo=nm,precision=uncertain,min_gap=df.brecha.min(),max_gap=df.brecha.max(),min_exc=df.exceso_min.min(),max_exc=df.exceso_min.max(),min_ratio=df.ganancia_condicional.min(),max_ratio=df.ganancia_condicional.max(),frac_min=(np.log(df.crece_a)/np.log(df.ganancia)).min(),frac_max=(np.log(df.crece_a)/np.log(df.ganancia)).max()))
 return rows
def days(q):
 rows=[]
 for label in TARGET:
  f,a=q[label]
  u=run0(*f.mean(0),*a.mean(0))
  for j in [0,1]:
   z=str(j)
   for minutes in [.5,1,1.5,2,3,4,5,6,9,10,12,15,20,30,45,60,90,120,240]:
    c=minutes/3
    L,U=moments(u['m'+z],u['s'+z],c)
    sA=1-(1-u['max_ceros'+z])*(-np.expm1(-u['rapida'+z]*c))
    sB=np.exp(-u['alta'+z]*c)*u['porcion'+z]+(1-u['porcion'+z])*np.exp(-u['lenta'+z]*c)
    assert L-1.e-10<=sA<=U+1.e-10 and L-1.e-10<=sB<=U+1.e-10
    rows.append(dict(grupo=label,visita=j,minutos=minutes,act_min=1-U,act_max=1-L,con_nulos=1-sA,sin_nulos=1-sB))
 return rows
def validate(q,num=150):
 rng=np.random.default_rng(54033)
 checks=[]
 for label in TARGET:
  f,a=q[label]
  g=run0(*f.mean(0),*a.mean(0))
  checks.extend([(g['m0'],g['s0'],g['ganancia'],'grupo'),(g['m1'],g['s1'],1/g['ganancia'],'grupo')])
 for j in range(num):
  lam=rng.exponential(rng.uniform(.25,10),size=9)
  lam[0]=0
  w=rng.dirichlet(np.ones(len(lam)))
  mu=lam@w;s=w@np.exp(-lam);c=np.exp(rng.uniform(-2,2))
  m=lam*c
  lo,hi=moments(mu,s,c)
  assert lo-1.e-10<=w@np.exp(-m)<=hi+1.e-10
  checks.append((mu,s,c,'sim'))
 rows=[]
 for mu,s,c,code in checks:
  B,p=atom(mu,s)
  m0=-np.log(s)
  # Large atom at M approximates the supremum or infimum involving Lambda -> infinity.
  M=1.e7
  def z(x):
   p=(mu-x)/(M-x)
   return (1-p)*np.exp(-x)-s
  h=brentq(z,0,m0)
  mesh=np.unique(np.r_[0,np.geomspace(.0001,300,250),h,m0,B,mu,M])
  E=np.stack([np.ones(len(mesh)),mesh,np.exp(-mesh)])
  b=np.array([1.,mu,s])
  ok=[]
  for sign in [1,-1]:
   t=linprog(sign*np.exp(-mesh*c),A_eq=E,b_eq=b,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1.e-9,'dual_feasibility_tolerance':1.e-9})
   assert t.success,t.message
   assert np.max(abs(E@t.x-b))<1.e-6
   ok.append(t.fun*sign)
  target=moments(mu,s,c)
  err=abs(np.array(ok)-target)
  assert err.max()<5.e-5,(err,mu,s,c)
  rows.append(dict(origen=code,media=mu,silencio=s,c=c,min0=target[0],max0=target[1],lpmin=ok[0],lpmax=ok[1],error=max(err)))
 return rows
def audit(folder,out):
 q=panels(folder)
 df=emit(out,'ca_ventana',examples(q))
 b=emit(out,'ca_sensibilidad',list(combos(q)))
 c=emit(out,'ca_esquinas',perturbs(q))
 h=emit(out,'ca_duracion',days(q))
 print(df[['grupo','ganancia','crece_a','ganancia_condicional','a1_min','a1','a1_max','brecha','exceso_min','max_ceros0','max_ceros1']].round(5).to_string(index=False),flush=True)
 print(b.query("grupo=='A_T' and (analisis=='extremos' or (analisis=='omitir' and metrica in ['brecha','ganancia','exceso_min']))").round(5).to_string(index=False),flush=True)
 print(c.query("grupo=='A_T'").round(5).to_string(index=False),flush=True)
 v=emit(out,'ca_valida_lp',validate(q))
 print('LP',len(v),v.error.max())
if __name__=='__main__':audit(*prep([1,5,'S6'],__doc__))
