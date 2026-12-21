from base import *
from python_calamine import CalamineWorkbook
from functools import lru_cache
def embook(q,sh=0):
 p=next(F.glob('*0468*s%03d.xls'%q))
 t=CalamineWorkbook.from_path(str(p)).get_sheet_by_index(sh).to_python()
 return pd.DataFrame(t[1:],columns=t[0])
def traits():
 d=embook(3).set_index('Case Number')[['Group']]
 e=embook(5).set_index('Case Number')
 assert set(d.index)==set(e.index) and len(d)==len(e)==41
 y=pd.get_dummies(d.Group,dtype=float).rename(columns={'CT':'Control'}).join(e.apply(pd.to_numeric,errors='coerce'))
 y.columns=[a if a in ['AD','AsymAD','Control'] else a.lower().replace(' ','_') for a in y.columns]
 return y
def corrfiles():
 dest=C/'emory_cor.parquet'
 if not dest.exists():
  tabs=[];w=CalamineWorkbook.from_path(str(next(F.glob('*0468*s013.xls'))))
  for i,q in enumerate(w.sheet_names):
   s=w.get_sheet_by_index(i).to_python()
   a=pd.DataFrame(s[1:],columns=s[0])
   assert len(a)==8212
   a=a[['measure1','r','n','P']].rename(columns={'measure1':'par'})
   assert a.par.is_unique
   for k in ['r','n','P']:a[k]=pd.to_numeric(a[k],errors='coerce')
   a['rasgo']=q
   tabs.append(a)
  u=pd.concat(tabs,ignore_index=True);u.to_parquet(dest,index=False)
 return pd.read_parquet(dest)
SKEYS=['AsymAD','Control','spine_density','spine_length','volume','head_diameter']
PT=['thin_spine_density','stubby_spine_density','mushroom_spine_density','filopodia_spine_density']
def collect():
 y=traits()
 m=corrfiles()
 t=m.pivot(index='par',columns='rasgo',values='r')
 u=m.pivot(index='par',columns='rasgo',values='n')
 valid=u[SKEYS+['AD']].eq(41).all(axis=1)
 t=t.loc[valid]
 assert y[SKEYS+PT+['AD']].notna().all().all()
 gt=['Control','AD','AsymAD']
 assert u.loc[valid,SKEYS+PT].eq(41).all().all()
 er=(t[gt]@y[gt].std(axis=0)).abs()
 mm=m[m.par.isin(t.index)&m.rasgo.isin(SKEYS+PT+['AD'])]
 p=stats.t.sf(abs(mm.r)*np.sqrt(39/(1.-mm.r**2)),39)*2
 p_err=abs(mm.P-p)
 assert p_err.max()<1.e-6
 bounds=[gt[0:1]+['AsymAD']+['spine_density'],SKEYS,SKEYS+PT]
 rr=[]
 for i,ls in enumerate(bounds):
  a=t[ls].to_numpy(dtype=float)
  H=y[ls].corr().values
  res=1-np.sum(a*(a@np.linalg.pinv(H)),axis=1)
  rr.append(dict(escenario=i+1,m=len(t),k=len(ls),negativos=int((res < -1.e-6).sum()),minimo=res.min(),maximo=res.max(),
     identidad=er.max(),p_error=p_err.max(),n_p=len(mm),condicion=np.linalg.cond(H)))
 return y,t,pd.DataFrame(rr)
def partial(y,t,j,ctrl):
 # Protein in SD units and an unstandardized predictor variable j.
 selectors=[j]+ctrl
 A=y[selectors].corr().values
 G=np.linalg.inv(A)
 TT=t[selectors].values
 coeff=TT@G
 n=len(y);df=n-len(selectors)-1
 res=1.-(coeff*TT).sum(axis=1)
 assert min(res)>-1.e-6
 se=np.sqrt(np.maximum(res,0.)*G[0,0]/df)
 stat=coeff[:,0]/se
 r=stat/np.sqrt(df+stat**2)
 p=stats.t.sf(abs(stat),df)*2.
 sc=y[j].std();b=coeff[:,0]/sc
 se0=se/sc;ci=stats.t.ppf(.975,df)*se0
 return pd.DataFrame(dict(par=t.index,n=n,efecto=j,controles=' + '.join(ctrl),df=df,b=b,li=b-ci,ls=b+ci,se=se0,
         beta=coeff[:,0],r=r,p=p,q=bh(p),puesto=stats.rankdata(-r,method='min')))
def main():
 y,t,checks=collect()
 print(report(checks,None,9),flush=True);save(checks,'emory_validacion')
 assert checks.identidad.max()<1.e-6 and checks.iloc[:2].negativos.sum()==0
 tests=[('grupo0','AsymAD',['Control']),('grupo','AsymAD',['Control','spine_density']),('densidad','spine_density',['Control','AsymAD']),
        ('densidad0','spine_density',[]),('grupo_forma','AsymAD',['Control']+SKEYS[2:])]
 for j in SKEYS[3:]+PT:
  tests.append((j,j,['Control','AsymAD','spine_density']))
  tests.append(('previo_'+j,j,[]))
 if checks.negativos.sum()==0:
  tests.append(('grupo_tipos','AsymAD',['Control']+PT))
 lst=[]
 for name,j,ctrl in tests:
  s=partial(y,t,j,ctrl)
  s['modelo']=name
  s['gen']=s.par.str.split('|',regex=False).str[0]
  s['uniprot']=s.par.str.split('|',regex=False).str[-1]
  lst.append(s)
 g=pd.concat(lst,ignore_index=True);g.to_parquet(C/'emory_contraste.parquet',index=False)
 nr=g[g.gen.eq('NRN1')]
 pr=nr[nr.modelo.isin(['grupo','densidad'])].copy()
 assert len(pr)==2
 pr['holm']=holm(pr.p)
 save(pr,'emory_principal')
 save(g[g.gen.isin(['NRN1','SNAP25','CD47','GATM','VAMP2','DLG4','SYP','OLFM1','OLFM3','VGF','NPTX2'])|(g.puesto<15)|g.q.lt(.05)],'emory_resumen')
 save(g.groupby('modelo').agg(m=('par','size'),q05=('q',lambda a:(a<.05).sum()),min_p=('p','min'),min_q=('q','min')).reset_index(),'emory_universo')
 print(report(nr[nr.modelo.isin([q[0] for q in tests if not q[0].startswith('previo_')])],'modelo n b r p q puesto',5))
if __name__=='__main__':main()
