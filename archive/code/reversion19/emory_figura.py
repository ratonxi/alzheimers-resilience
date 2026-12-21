"""Lectura cuantitativa de gráficos abiertos. Nunca escribimos observaciones de los paneles."""
from emory_tau import *
from itertools import combinations
from pypdf import PdfReader
from collections import Counter
import logging
logging.getLogger('pypdf').setLevel(logging.ERROR)

import numpy as np,pandas as pd
def dots(ops):
 out=[];color=None
 for i,(a,q) in enumerate(ops):
  if q==b'scn':color=tuple(a)
  if q==b'cm' and [r[1] for r in ops[i+1:i+5]]==[b'm',b'c',b'c',b'f'] and ops[i+1][0]==[0,0]:
   e=ops[i+2][0]
   if len(e)==6 and e[0]==0 and e[-1]==0 and e[2]<-1.6 and e[4]==e[2] and -2.8<e[1]<-1.5:
    out.append(dict(x=float(a[-2]+e[4]/2),y=float(a[-1]),d=-float(e[4]),c=float(color[0])))
 return pd.DataFrame(out)
def panels():
 p=public('PMC13095402.1.pdf',pmc('13095402').replace('.xml','.pdf'))
 page=PdfReader(p).pages[15]
 u=dots(page.get_contents().operations)
 v=u[u.c<.2].copy()
 pan={'A':u[u.c>.2],'B':v[v.y>580],'C':v[(v.y.between(400,580))&(v.x<330)],'D':v[(v.y.between(400,580))&(v.x>330)],'E':v[(v.y.between(250,400))&(v.x>330)],'F':v[(v.y.between(250,400))&(v.x<330)],'G':v[v.y<250]}
 assert [len(pan[k]) for k in 'ABCDEFG']==[41,38,38,38,20,41,41]
 return {k:v.sort_values('y').reset_index(drop=True) for k,v in pan.items()}
def compatible(d,x):
 # Find a shared subset by distributions, not by participant identities.
 miss=np.array(list(combinations(range(len(d)),len(d)-len(x))))
 mask=np.ones((len(miss),len(d)),dtype=bool)
 mask[np.arange(len(miss))[:,None],miss]=False
 pool=st(np.tile(d,(len(miss),1))[mask].reshape(len(miss),len(x)).T).T
 errors=abs(st(x)-pool).max(axis=1)
 a,b=np.sort(errors)[:2]
 assert a<1.e-4 and b>1.e-3
 return mask[errors.argmin()],a,b
def data_graph(pan):
 y,t,_=collect();v,z,ll=pieces(y,t)
 code={'B':NN[0],'C':NN[1],'D':NN[2],'E':'MMSE','F':'BRAAK','G':DEN}
 s=t.loc['NRN1|Q9NPD7']
 checks=[];n=41
 dz=st(pan['G'].y)
 d=pd.get_dummies(pan['A'].c.map({.48627:'AsymAD',.65882:'Control',.93725:'AD'}),dtype=float)
 assert np.all(d[GR].sum().values==v[GR].sum().values)
 d['Z']=dz
 assert max(abs(st(pan['A'].y)-dz))<.00075
 assert max(abs(st(pan['F'].y)-dz))<.00015
 assert min(np.diff(dz))>1.e-3
 for k in 'BCDEFG':
  col=code[k];j=pan[k]
  u=v[col].dropna() if k!='E' else pd.to_numeric(embook(3).MMSE,errors='coerce').dropna()
  xn=st(j.x)
  dif=abs(np.sort(st(u))-np.sort(xn)).max()
  assert dif<5e-5
  r=j.x.corr(j.y);ref=s.get(col,np.nan);er=abs(r-ref)
  if k!='F':assert er<4.e-5,(k,er)
  sel=np.ones(41,dtype=bool);m0=m1=np.nan
  if k in 'BCD':
   sel,m0,m1=compatible(dz,j.y)
   if k=='B':ini=sel
   else:assert np.all(ini==sel)
  if k!='E':
   a=xn*u.std()+u.mean()
   if k!='G':
    assert max(abs(a-a.round()))<1e-4
    a=a.round()
   d.loc[sel,col]=a
  checks.append(dict(panel=k,variable=col,n=len(j),r_puntos=r,r_tabla=ref,error_r=er,error_x=dif,err_menor=m0,err_siguiente=m1))
 for name in ['A','F','G']:
  d['z_'+name]=st(pan[name].y)
  a=stats.f_oneway(*[d.loc[d[g]==1,'z_'+name] for g in GR])
  assert abs(a.statistic-10)<.01 and abs(a.pvalue-.00032)<1.e-5
 for sh in [[],NN]:
  columns=[DEN,'BRAAK']+sh
  for g in GR:
   u=v.loc[v[g].eq(1),columns].dropna()
   a=d.loc[d[g].eq(1),columns].dropna()
   assert len(a)==len(u)
   assert abs(a.to_numpy().mean(axis=0)-u.to_numpy().mean(axis=0)).max()<1.e-4
   assert abs(a.cov()-u.cov()).max().max()<1.e-4
   assert abs(u.cov().to_numpy()-a.cov().to_numpy()).max()<1.e-4
 return d,pd.DataFrame(checks)
def moments(d,v,x,adj,use):
 # X'X obtained from the clinical spreadsheet, X'Y from independent graphical panels.
 cols=[x]+adj
 f=v.loc[use(v),cols];g=d.loc[use(d),cols+['Z']]
 assert len(f)==len(g)
 H=f.cov().values*(len(f)-1)
 a=g.cov().values[:-1,-1]*(len(f)-1)
 return np.linalg.solve(H,a)[0]
def sens(d,x,adj):
 t=d[adj+[x,'Z','z_F','z_A','z_G']].dropna()
 ix=t.columns.get_loc(x)
 a=np.column_stack([np.ones(len(t)),t[adj+[x]].values])
 w=np.linalg.pinv(a)[-1]
 b=w@t[['z_F','z_A','z_G']].values
 rng=np.random.default_rng(4113)
 # Observed cross-panel ordinate spread plus a conservative pointwise error.
 bs1=max(b)-min(b)
 den_t=t[DEN].values if DEN in adj else None
 if den_t is not None:
  f=np.repeat(a[np.newaxis,:,:],500,axis=0)
  f[:,:,adj.index(DEN)+1]+=rng.uniform(-1e-4,1e-4,size=(500,len(t)))
  a_perturbed=np.linalg.pinv(f)[:,-1,:]@t.Z.values
  bs2=max(abs(a_perturbed-b[-1]))
 else:bs2=0.
 return dict(delta_y=bs1,delta_x=bs2)

def estimates(d):
 v=extras(traits())
 v,_,_=pieces(traits(),corrfiles().pivot(index='par',columns='rasgo',values='r').loc[['NRN1|Q9NPD7']])
 earlier=tab('emory_tau')
 out=[]
 for label,seq in [('general',lambda a:configs(a)),('lesiones',lambda a:configs_tau(a,a.FrontalNFT.notna()))]:
  for j,(tag,k,adj) in enumerate(seq(d)):
   if tag in ['solo_clasif','todos_suma','casos_suma'] or not set(adj).issubset(d.columns):continue
   def keep(a):return list(seq(a))[j][1]
   a=d[k]
   r=regress(a,'AsymAD','Z',adj)
   b2=moments(d,v,'AsymAD',adj,keep)
   assert abs(r['b']-b2)<.00025,(tag,r['b'],b2)
   chk=earlier[(earlier.modelo==tag)&(earlier.base==label)].iloc[0]
   assert chk.minimo-2.e-4<=r['b']<=chk.maximo+2.e-4
   out.append(dict(modelo=tag,base=label,n_asym=int(a.AsymAD.sum()),n_ad=int(a.AD.sum()),**r,**sens(a,'AsymAD',adj),err_momento=abs(b2-r['b'])))
 return pd.DataFrame(out)
def within(d):
 out=[]
 for tag in [*GR,'casos','todos']:
  s=d[d[tag]==1] if tag in GR else d[d.Control==0] if tag=='casos' else d
  for x in [DEN,'BRAAK','FrontalNFT']:
   u=s[[x,'Z']].dropna()
   if u[x].std()<.001:continue
   try:r=regress(u,x,'Z')
   except AssertionError:continue
   out.append(dict(grupo=tag,predictor=x,**r,rho=stats.spearmanr(u[x],u.Z).statistic))
 return pd.DataFrame(out)
def different(d):
 s=d[d.Control.eq(0)].copy()
 out=[]
 for x in [DEN,'BRAAK']:
  s['ix']=s.AsymAD*(s[x]-s[x].mean())
  for k in [[x],[DEN,'BRAAK']]:
   r=regress(s,'ix','Z',k+['AsymAD'])
   out.append(dict(variable=x,ajuste=','.join(k),**r))
 return pd.DataFrame(out)
def main():
 d,checks=data_graph(panels())
 d['sub']=0.  # Never used as an adjustment. Excluded in estimates.
 print(report(checks,None,6),flush=True)
 a=estimates(d);t=within(d);i=different(d)
 for df,s in [(a,'ajuste'),(t,'dentro'),(i,'interaccion'),(checks,'comprobacion')]:save(df,'emory_fig_'+s)
 print(report(a,'base modelo n b li ls p p_ols omite_min omite_max palanca',3))
 print(report(t,'grupo predictor n r rho p',3));print(report(i,'variable ajuste b p',3))
if __name__=='__main__':main()
