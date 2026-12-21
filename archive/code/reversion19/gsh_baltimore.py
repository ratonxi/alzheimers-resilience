from noct_medidas import *
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from math import comb
import re
def word(j):
 import requests
 h=['2e511bc3f211e5b7c81b658464cd010ce9f495b4f3b710c51c18d6f724b35848','5225c7329908d4465d0d1e89ca1c99377c5b801de034a6990313df276632ae54','368da7fcdbb8f03656c5c6684e0f2853fac78bf9a59abe83993fa32033de7628'][j-2]
 n=f'pmed.1003012.s00{j}.docx';p=F/('PMC6980402__'+n)
 if not p.exists():
  r=requests.get('https://pmc-oa-opendata.s3.amazonaws.com/PMC6980402.1/'+n,timeout=60)
  r.raise_for_status()
  assert hashlib.sha256(r.content).hexdigest()==h
  F.mkdir(exist_ok=True);p.write_bytes(r.content)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==h
 with ZipFile(p) as z:rt=ET.fromstring(z.read('word/document.xml'))
 ns='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
 f=lambda s:''.join(t.text or '' for t in s.iter(ns+'t')).strip()
 return [[f(cell) for cell in x.iter(ns+'tc')] for x in rt.iter(ns+'tr')]
REG=['ITG','MFG','CB'];LABEL=['AD','ASY','CN'];LAB=[a+'_'+b for a in REG for b in LABEL]
G='Glutathione (GSH)';O='Glutathione (GSSG)'
T='GSH + 2 GSSG'
P='GSH / (GSH + 2 GSSG)'
def value(s):
 return float(s.replace('*','').strip())
def tables():
 a,b,c=map(word,[2,3,4])
 assert np.array([a[0][1],b[1][1]]).tolist()==['Annotation','AD']
 assert b[0][1:]==REG and b[1][1:]==LABEL*3
 mp={'N-Acetylglutamic acid':'N-Acetyl glutamic acid','Ala':'Alanine','Cys':'Cysteine','Asp':'Aspartate',
  'Gln':'Glutamine','Glu':'Glutamate','Met':'Methionine','Arg':'Arginine','Glutathione (GSSG) divalent':O,
  'N-Acetylaspartic acid*':'N-Acetyl aspartic acid','Urea*':'Urea'}
 d={mp.get(x[1],x[1]):[int(x[4]),value(x[5])] for x in [a[1]]+a[3:] if x[1]!='Spermine'}
 assert set(d)==set(t[0] for t in b[2:]) and len(d)==26
 h=pd.DataFrame([[t[0],*d[t[0]],*map(value,t[1:])] for t in b[2:]],columns=['nombre','n1','media1']+LAB).set_index('nombre')
 h['absoluto']=~h.index.isin(['N-Acetyl aspartic acid','Urea'])
 tsv(h.reset_index(),'blsa')
 return h
def comp(n,p):
 for a in itertools.combinations(range(1,n+p),p-1):
  yield np.diff(np.array([0,*a,n+p]))-1
def audit(h):
 sh=h.loc[h.n1.eq(120)&h.absoluto]
 x=sh[LAB].to_numpy()
 s=sh.media1.to_numpy()
 mats=np.array(list(comp(9,9)))
 assert len(mats)==comb(17,8)==24310
 plans=np.tile([17,13,13],3)-mats
 assert (plans.sum(1)==120).all() and (plans>0).all()
 delta=plans@x.T/120-s
 good=np.abs(delta)<=.05051
 report=[]
 for j in np.argsort(-good.sum(1))[:5]:
  report.append(dict(zip(LAB,plans[j]))|dict(coinciden=int(good[j].sum()),maximo=abs(delta[j]).max(),rms=np.mean(delta[j]**2)**.5))
 tsv(report,'blsa_pesos')
 k=good.sum(1).argmax()
 print(len(sh),pd.Series(good.sum(1)).value_counts().sort_index().tail(6).to_dict(),plans[k])
 print('LS',np.linalg.lstsq(x,s,rcond=None)[0]*120)
 z=pd.DataFrame(dict(nombre=sh.index,global1=s,ponderado=plans[k]@x.T/120,delta=delta[k],minimo=delta.min(0),maximo=delta.max(0)))
 print(z.round(4).to_string(index=False))
 tsv(z,'blsa_cotejo')
 print('GSH',plans[k]@h.loc[G,LAB].values/120,'S1',h.loc[G,'media1'])
 return plans,good
def contrastes(h):
 d=h[LAB].copy()
 d.loc[T]=d.loc[G]+2*d.loc[O]
 d.loc[P]=d.loc[G]/d.loc[T]
 d.loc['GSH/GSSG']=d.loc[G]/d.loc[O]
 d.loc['MetO/Met']=d.loc['Methionine sulfoxide']/d.loc['Methionine']
 d.loc['SAM/SAH']=d.loc['S-Adenosylmethionine']/d.loc['S-Adenosylhomocysteine']
 d.loc['Gln/Glu']=d.loc['Glutamine']/d.loc['Glutamate']
 tsv(d.reset_index(),'blsa_derivados')
 rows=[]
 for t1,t2 in [('AD','ASY'),('ASY','CN'),('AD','CN')]:
  for j in REG:
   x=d[j+'_'+t1];y=d[j+'_'+t2];c=d['CB_'+t1];e=d['CB_'+t2]
   v=pd.DataFrame(dict(primero=x,segundo=y,dif=x-y,pct=100*(x/y-1),dif_CB=c-e,pct_CB=100*(c/e-1),
          dd=(x-y)-(c-e),rel_CB=100*((x/y)/(c/e)-1)))
   rows.append(v.reset_index().assign(contraste=t1+'-'+t2,area=j))
 z=tsv(pd.concat(rows,ignore_index=True),'blsa_contrastes')
 g=z[z.nombre.isin([G,O,T])].pivot(index=['contraste','area'],columns='nombre',values='dif')
 assert np.allclose(g[G]+2*g[O],g[T])
 r=pd.DataFrame(dict(delta_GSH=g[G],delta_doble_GSSG=2*g[O],delta_equivalentes=g[T],compensacion_pct=-200*g[O]/g[G],
   factor_GSSG_cero=-g[G]/g[O]))
 tsv(r.reset_index(),'blsa_intercambio')
 print(r.loc['AD-ASY'].round(4).to_string())
 print(z[z.nombre.isin([G,O,T,P])&z.contraste.eq('AD-ASY')].round(4).to_string(index=False))
def limites(h,plans,good):
 from scipy.optimize import linprog
 sh=h.loc[h.n1.eq(120)&h.absoluto]
 x=sh[LAB].to_numpy();s=sh.media1.to_numpy()
 # No use of priors on grouping. Relax to any non-negative weights summing to one.
 # Minimize max |sum w*x - global|/global.
 y=x/s[:,None]
 r=linprog([0]*9+[1],A_ub=np.column_stack([np.r_[y,-y],-np.ones(len(y)*2)]),
 b_ub=np.r_[np.ones(len(y)),-np.ones(len(y))],A_eq=[[1.]*9+[0]],b_eq=[1],bounds=(0,None),method='highs')
 assert r.success
 # Certify infeasibility with rounding via linear programming on actual units.
 r2=linprog([0]*9+[1],A_ub=np.column_stack([np.r_[x,-x],-np.ones(len(y)*2)]),
 b_ub=np.r_[s,-s],A_eq=[[1.]*9+[0]],b_eq=[1],bounds=(0,None),method='highs')
 assert r2.success
 w=h.loc[O,LAB].to_numpy(float)
 bound=(np.tile([17,13,13],3)@w-9*min(w))/120
 assert np.isclose(bound,(plans@w/120).max())
 print('relax',r.fun,r2.fun,'bound',bound)
 den=plans@x.T/120-s
 assert (abs(den)<=.05051).sum(1).max()==6
 j=int((abs(den)<=.05051).sum(1).argmax())
 out=[dict(combinaciones=len(plans),metabolitos=len(s),max_coinciden=good.sum(1).max(),max_coinciden_flex=(np.abs(den)<=.501).sum(1).max(),
   GSSG_max=bound,GSSG_S1=h.loc[O,'media1'],GSSG_max_redondeo=bound+.0005,GSSG_min_S1=h.loc[O,'media1']-.05,
   relajada_abs=r2.fun,relajada_pct=100*r.fun)]
 tsv(out,'blsa_limites')
 # Independent certificate with normalized dual weights and any convex coefficients, counts irrelevant.
 a=r2.ineqlin.marginals
 v=a[:len(s)]-a[len(s):]
 value=s@v-np.max(x.T@v)
 assert abs(r2.fun-value)<1e-6 and np.sum(abs(v))<=1.00001
 tsv(pd.DataFrame(dict(nombre=sh.index,peso=v,media1=s)),'blsa_certificado')
if __name__=='__main__':
 h=tables()
 u,v=audit(h)
 contrastes(h);limites(h,u,v)
