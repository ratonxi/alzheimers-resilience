"""Reanalysis of figures 7 and S7 from Ellingford et al., Neuron 2026.
Explores all unidentified within-group matchings. No individual output.
"""
from auditar_calcio import *
from math import comb,factorial
def receptor_tables(folder):
 cols={'WT':'sano','Control':'sano','BACE-I & DOX':'doble','Untreated':'enfermo','Moderate':'moderado','Severe':'severo'}
 tabs={}
 for key in ['7B','S7L','S7M','7D','S7N','S7K']:
  d=col(folder,key[:-1],key).rename(columns=cols)
  tabs[key]={k:d[k].dropna().to_numpy() for k in d}
  assert all((u>0).all() for u in tabs[key].values())
 for key in ['7B','S7L','S7M']:assert set(tabs[key])=={'sano','doble','enfermo'}
 for key in ['7D','S7N']:assert set(tabs[key])=={'sano','severo','moderado'}
 return tabs
def rawstats(z):
 a=[]
 for nm,entries in z.items():
  F,p=stats.f_oneway(*entries.values())
  if nm=='7B':assert abs(F-4.49)<.005
  if nm=='7D':assert abs(F-5.75)<.005
  for k,v in entries.items():
   a.append(dict(hoja=nm,grupo=k,n=len(v),media=v.mean(),geo=np.exp(np.log(v).mean()),sd=v.std(ddof=1),F=F,p=p))
 return a
def compatible(z):
 out=[]
 for k,a in z['7B'].items():
  for ref in ['S7L','S7M']:
   x=z[ref][k]
   assert len(x)==len(a)
   diff=a-np.array(list(permutations(x)))
   exc=np.maximum(0,diff)
   prop=a/np.array(list(permutations(x)))
   n=len(a)
   out.append(dict(grupo=k,denominador=ref,n=n,n_repetidos=int(sum(a==x)),n_igual_conjunto=len(set(a)&set(x)),media_num=a.mean(),media_den=x.mean(),
     razon_medias=a.mean()/x.mean(),enlaces=factorial(n),compatibles=int((exc.max(axis=1)==0).sum()),fuera_min=(diff>0).sum(axis=1).min(),fuera_max=(diff>0).sum(axis=1).max(),
     minimo_exceso=exc.mean(axis=1).min(),minimo_max=prop.max(1).min(),mismo_orden_max=prop[0].max(),mayor=prop.max()))
 return out
def onegroup(z,sp,g):
 if sp=='raton':
  num,den=z['7B'][g],z['S7L'][g]
  vals=num/np.asarray(list(permutations(den)))
 elif sp=='humano':
  num,den=z['7D'][g]/100,z['S7N'][g]
  vals=num*np.asarray(list(permutations(den)))
 else:raise ValueError(sp)
 assert np.isclose(np.ptp(np.log(vals).mean(1)),0.)
 return vals
def allp(x,y):
 # Two-sided exact reallocation for unpaired means with absolute difference.
 n=x.shape[1];m=y.shape[1]
 choices=np.asarray(list(combinations(range(n+m),n)),dtype=int)
 inc=np.zeros((len(choices),n+m))
 inc[np.arange(len(choices))[:,None],choices]=1.
 contrast=inc/n-(1-inc)/m
 a=x@contrast[:,:n].T;b=y@contrast[:,n:].T
 # First allocation is the observed group split.
 assert np.allclose(a[:,0],x.mean(1)) and np.allclose(b[:,0],-y.mean(1))
 z=np.zeros((len(x),len(y)))
 bs=max(1,int(2.e6/(len(y)*len(choices))))
 for j in range(0,len(x),bs):
  w=np.abs(a[j:j+bs,None,:]+b[None,:,:])
  z[j:j+bs]=np.mean(w>=w[:,:,:1]-1.e-10,axis=2)
 return z
def welch(x,y):
 n=x.shape[1];m=y.shape[1]
 mu=x.mean(1)[:,None]-y.mean(1)
 a=x.var(axis=1,ddof=1)[:,None]/n;b=y.var(axis=1,ddof=1)/m
 df=(a+b)**2/(a*a/(n-1)+b*b/(m-1))
 se=(a+b)**.5;t=mu/se;w=stats.t.ppf(.975,df)*se
 p=stats.t.sf(abs(t),df)*2
 for j,k in [(0,0),(-1,-1)]:
  test=stats.ttest_ind(x[j],y[k],equal_var=False)
  assert np.allclose([test.df,test.statistic,test.pvalue],[df[j,k],t[j,k],p[j,k]])
 return dict(b=mu,t=t,p=p,gl=df,li=mu-w,ls=mu+w)
def summarize0(sp,label,a,b,x,y,primary):
 lx=np.log(x);ly=np.log(y)
 u=welch(lx,ly);r=welch(x,y)
 v=allp(lx,ly);q=allp(x,y)
 assert np.ptp(u['b'])<1.e-10
 d=u['b'][0,0];H=lambda h:100*(np.exp(h)-1)
 omx=(lx.sum(1,keepdims=True)-lx)/(x.shape[1]-1)-ly[0].mean()
 omy=lx[0].mean()-(ly.sum(1,keepdims=True)-ly)/(y.shape[1]-1)
 dm=np.r_[omx.ravel(),omy.ravel()]
 ratio=x.mean(1)[:,None]/y.mean(1)
 prob=np.empty((len(x),len(y)))
 for i,z in enumerate(x):
  temp=z[None,:,None]-y[:,None,:]
  prob[i]=((temp>0)+.5*(temp==0)).mean((1,2))
 return dict(especie=sp,medida=label,grupo=a,referencia=b,primaria=primary,n1=x.shape[1],n0=y.shape[1],enlaces1=len(x),enlaces0=len(y),asignaciones=comb(x.shape[1]+y.shape[1],x.shape[1]),
  geo_1=np.exp(lx[0].mean()),geo_0=np.exp(ly[0].mean()),delta=d,porcentaje=H(d),inferior=H(u['li'].min()),superior=H(u['ls'].max()),
  pmin=u['p'].min(),pmax=u['p'].max(),orden_p=u['p'][0,0],perm_orden=v[0,0],perm_min=v.min(),perm_max=v.max(),om_min=H(dm.min()),om_max=H(dm.max()),
  razon_arit_min=100*(ratio.min()-1),razon_arit_max=100*(ratio.max()-1),orden_arit=100*(ratio[0,0]-1),arit_pmin=r['p'].min(),arit_pmax=r['p'].max(),arit_perm_min=q.min(),arit_perm_max=q.max(),
  U_orden=prob[0,0],Umin=prob.min(),Umax=prob.max())
def comparisons(z):
 rows=[]
 for sp,seq,ref in [('raton',['doble','sano','enfermo'],['7B','S7L','S7M']),('humano',['severo','moderado','sano'],['7D','S7N'])]:
  for a,b in combinations(seq,2):
   for j,key in enumerate(['combinada']+ref):
    def arrays(g):
     if j==0:return onegroup(z,sp,g)
     return z[key][g][None,:]
    rows.append(summarize0(sp,key,a,b,arrays(a),arrays(b),j==0 and a==seq[0] and b==seq[1]))
 t=pd.DataFrame(rows)
 sel=t.primaria
 assert sel.sum()==2
 t.loc[sel,'holm_principal']=holm(t.loc[sel,'perm_max'])
 t['holm_familia']=holm(t.perm_max)
 return t
def validate():
 rng=np.random.default_rng(24862)
 for n,m in [(3,4),(4,5),(5,5),(5,6)]:
  x=rng.normal(size=(6,n));y=rng.normal(size=(4,m))
  t=allp(x,y)
  for i,j in product(range(len(x)),range(len(y))):
   v=np.r_[x[i],y[j]]
   b=np.arange(n+m)
   target=abs(x[i].mean()-y[j].mean())
   vals=[]
   for a in combinations(b,n):
    k=np.isin(b,a)
    vals.append(abs(v[k].mean()-v[~k].mean()))
   assert abs(t[i,j]-np.mean(np.asarray(vals)>=target-1.e-10))<1.e-12
def audit(folder,out):
 validate()
 z=receptor_tables(folder)
 a=emit(out,'ca_receptor',rawstats(z))
 h=emit(out,'ca_compatibilidad',compatible(z))
 w=emit(out,'ca_empareja',comparisons(z))
 t=w[w.medida.eq('combinada')]
 print(a.round(3).to_string(index=False),flush=True)
 print(h[['grupo','denominador','n_repetidos','n','enlaces','compatibles','fuera_min','minimo_max','razon_medias']].round(5).to_string(index=False),flush=True)
 print(t[['especie','grupo','referencia','porcentaje','inferior','superior','om_min','om_max','perm_min','perm_max','holm_principal','holm_familia','razon_arit_min','razon_arit_max','Umin','Umax']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':audit(*prep([7,'S7'],__doc__))
