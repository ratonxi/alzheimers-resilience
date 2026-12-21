"""Cálculos públicos, figuras 1 a 4. No necesita material de personas."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from python_calamine import CalamineWorkbook
import itertools, hashlib, os, math
D=Path(__file__).parent.resolve()
F=D/'fuentes'
R=D/'res'
def tsv(rows,name):
 f=pd.DataFrame(rows)
 R.mkdir(exist_ok=True)
 f.to_csv(R/('nc_'+name+'.tsv'),sep='\t',index=False,lineterminator='\n')
 return f
def readbook(k):
 name=f'Data_Sheet_{k}.xlsx'
 h=['40e2b1b8093974e67b0d8cb8ba987efec35d393aa96fc693518cfd0bdb7fc7cd',
 '6fa4f1575df3f8ed284ed75a19901549440e38c61e689634fbf21cc8921b548d'][k-1]
 p=F/('PMC12672471__'+name)
 if not p.exists():
  import requests
  url='https://pmc-oa-opendata.s3.amazonaws.com/PMC12672471.1/'+name
  r=requests.get(url,timeout=60);r.raise_for_status()
  assert hashlib.sha256(r.content).hexdigest()==h
  F.mkdir(exist_ok=True);p.write_bytes(r.content)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==h
 return CalamineWorkbook.from_path(str(p))
def contrast(x,e,n,c,log=False):
 x,e,c=np.asarray(x,float),np.asarray(e,float),np.asarray(c,float)
 n=np.broadcast_to(n,x.shape)
 w=np.abs(c)*e/(x if log else 1)
 b=c@(np.log(x) if log else x)
 se=np.linalg.norm(w)
 df=se**4/np.sum(w**4/(n-1))
 m=stats.t.ppf(.975,df)*se
 g=np.exp if log else lambda z:z
 return dict(escala='factor' if log else 'unidades',efecto=g(b),ee=se,gl=df,li=g(b-m),ls=g(b+m),p=2*stats.t.sf(abs(b/se),df),
    ee_min=max(0.,2*max(w)-sum(w)),ee_max=sum(w))
def grupos3():
 a,b,c,d=[np.asarray(readbook(1).get_sheet_by_index(k).to_python(),object) for k in range(4)]
 assert a[7,1]=='WT;NADP' and c[51,1]=='shNoct' and d[10,1]=='TH'
 x,e=c[50:54,4:].astype(float).T
 u,v,bu,bv=x
 i,j=u-bu,v-bv
 # Loss fraction of WT minus that of shNoct. Two exact orderings and their average.
 dtotal=i/u-j/v
 rows=[]
 for name,m in [('WT',i),('shNoct',j),('simetrico',(i+j)/2)]:
  base=m*(1/u-1/v)
  net=(i-j)*((1/u if name=='shNoct' else 1/v) if name!='simetrico' else (.5/u+.5/v))
  assert np.isclose(base+net,dtotal)
  rows.append(dict(conserva=name,basal_WT=u,basal_KD=v,final_WT=bu,final_KD=bv,perdida_WT=i,perdida_KD=j,
   pp_WT=100*i/u,pp_KD=100*j/v,figura_F_WT=c[55,4],figura_F_KD=c[56,4],pp_total=100*dtotal,
   pp_inicial=100*base,pp_cambio_neto=100*net,inicial_pct=100*base/dtotal,neto_pct=100*net/dtotal,
   umbral_escala=j/i,umbral_final_solo=bv/(v-i),umbral_inicial_solo=v/(i+bv),
   area_predicha_KD_si_perdida_igual=v-i,area_predicha_KD_si_frac_igual=v*bu/u))
 tsv(rows,'glutation')
 tests=[]
 def test(panel,x,e,n,contr):
  for key,vc in contr.items():
   for log in (False,True):
    tests.append(dict(panel=panel,variable=key,**contrast(x,e,n,vc,log)))
 test('3E',x,e,6,dict(basal=[-1,1,0,0],tras_BSO=[0,0,-1,1],perdida_WT=[1,0,-1,0],perdida_KD=[0,1,0,-1],
                     perdida_KD_menos_WT=[-1,1,1,-1],interaccion=[1,-1,-1,1]))
 for p,q in zip(['NADP','NADPH','cociente'],[7,11,16]):
  x,e=a[q:q+4,3:].astype(float).T
  test('1C_D_'+p,x,e,3,dict(basal=[-1,1,0,0],estres=[0,0,-1,1],interaccion=[1,-1,-1,1]))
 for n in itertools.product([5,6],repeat=3):
  for p,q in [('TH',11),('NeuN',16)]:
   x,e=d[q:q+3,2:].astype(float).T
   test('4D_'+p+'_' + ''.join(map(str,n)),x,e,n,dict(doble_vs_modelo=[0,-1,1],doble_vs_control=[-1,0,1]))
 tsv(tests,'contrastes')
 other=[]
 for i in range(5):
  wt,kd=b[17+i,[2,3,4]].astype(float),b[23+i,[2,3,4]].astype(float)
  assert wt[0]==kd[0]
  other.append(dict(t=wt[0],WT=wt[1],KD=kd[1],etiquetado_EE_WT=wt[2],etiquetado_EE_KD=kd[2],
   WT_desde_0=wt[1]-b[17,3],KD_desde_0=kd[1]-b[23,3],dif=kd[1]-wt[1],factor=kd[1]/wt[1],
   GSSG_WT=b[29+i,3],GSSG_KD=b[35+i,3],ratio_WT=b[5+i,3],ratio_KD=b[11+i,3]))
 o=tsv(other,'otro_reto')
 assert (o.etiquetado_EE_WT>o.WT).all() and (o.etiquetado_EE_KD>o.KD).all()
 counts=[]
 for name,k in [('TH',11),('NeuN',16)]:
  ctrl,model,both=d[k:k+3,2].astype(float)
  counts.append(dict(marcador=name,control=ctrl,modelo=model,doble=both,dif=both-model,razon=both/model,fraccion=(both-model)/(ctrl-model)))
 tsv(counts,'recuentos')
 t,h=np.array([v['razon'] for v in counts])
 z=d[[12,13,17,18],2:].astype(float)
 rat=t/h
 e1,e2,e3,e4=z[:,1]/z[:,0]
 errmin=np.hypot(abs(e1-e3),abs(e2-e4))
 errmax=np.hypot(e1+e3,e2+e4)
 tsv([dict(TH_NeuN_WT=d[11,2]/d[16,2],TH_NeuN_modelo=d[12,2]/d[17,2],TH_NeuN_doble=d[13,2]/d[18,2],
  factor=rat,sem_min=errmin,sem_max=errmax,
  minimo_ic_inf=rat*np.exp(-1.96*errmax),minimo_ic_sup=rat*np.exp(1.96*errmax),
  estrecho_inf=rat*np.exp(-1.96*errmin),estrecho_sup=rat*np.exp(1.96*errmin))],'TH_NeuN')
 v=[]
 for q in range(23,33):
  z=a[[q,q+12],2:].astype(float)
  assert z[0,0]==z[1,0]
  u,w=z[:,1];m=w/u
  v.append(dict(nivel=z[0,0],WT=u,KD=w,pp=w-u,umbral=m,**{'si_'+str(i):m/i for i in [1.1,1.25,1.5,2]}))
 tsv(v,'indicador_redox')
 return a

def cota(x,ex,y,ey,r,er,h=0,n=3):
 # Necessary even when each entry independently rounded to nearest 2h, h=0 literal.
 ym,rm=max(0,y-h),max(0,r-h)
 p,q=ym*rm,(y+h)*(r+h)
 delta=max(x-h-q,p-x-h,0.)
 cov=(n-1)*(ey+h)*(er+h)
 ki=(x-h)/(q+cov)
 ks=(x+h)/(p-cov) if p>cov else np.inf
 lower=upper=np.nan
 if n==3:
  # For triples with X=YR, Q² = (r*ey)²+(y*er)²+(yr)*(x−yr).
  # Bound f(z)=z*(x-z), z=yr, by endpoints and stationary point.
  z=min(q,max(p,(x+h)/2))
  ql=(rm*max(ey-h,0))**2+(ym*max(er-h,0))**2+min(p*(x-h-p),q*(x-h-q))
  qu=((r+h)*(ey+h))**2+((y+h)*(er+h))**2+z*(x+h-z)
  small=max(0,ey-h)*max(0,er-h)
  lower=max(0,np.sqrt(max(0,ql))-(ey+h)*(er+h),small-np.sqrt(max(0,qu)))
  upper=np.sqrt(max(0,qu))+(ey+h)*(er+h) if qu>=0 else -1.
 return dict(X=x,Y=y,R=r,eeX=ex,eeY=ey,eeR=er,tolerancia=h,delta_min=delta,cov_max=cov,pasa_cota=delta<=cov+1e-12,
   n_min=1+int(np.ceil(delta/((ey+h)*(er+h)))),escala_inf=ki,escala_sup=ks,
   eeXmin=lower,eeXmax=upper,pasa_ambas=(n==3 and delta<=cov+1e-12 and ex+h>=lower-1e-12 and ex-h<=upper+1e-12))
def cocientes(a):
 z=[]
 for h in [0,.005,.01,.025,.05]:
  for i,name in enumerate(['WT','shNoct','WT_estres','shNoct_estres']):
   vals=a[[11+i,7+i,16+i],3:].astype(float).flatten()
   result=cota(*vals,h)
   z.append(dict(grupo=name,**result))
 t=tsv(z,'razones')
 print(t.loc[t.tolerancia.eq(.005),['grupo','X','Y','R','delta_min','cov_max','n_min','escala_inf','escala_sup','pasa_ambas']].round(5).to_string(index=False))
 return t
def check():
 rng=np.random.default_rng(41347142)
 for j in [3,4,6,9,25]:
  a=rng.lognormal(0,1.5,size=(2,4000,j))
  y,r=a;x=y*r
  f=np.stack([x,y,r])
  u=np.stack([f.mean(-1),f.std(-1,ddof=1)/np.sqrt(j)],axis=2).transpose(1,0,2).reshape(-1,6)
  for v in u:
   for h,q in [(0,v),(.005,v.round(2))]:
    t=cota(*q,h,n=j)
    assert t['pasa_cota'] and (j!=3 or t['pasa_ambas']), (q,v,t)
    assert t['escala_inf']<=1.00000001 and t['escala_sup']>=.99999999
 print('40000 comprobaciones con datos compatibles, incluidas 8000 con n=3')
if __name__=='__main__':
 assert __debug__,'ejecutar sin -O'
 check();cocientes(grupos3())
