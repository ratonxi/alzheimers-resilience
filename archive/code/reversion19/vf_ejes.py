"""Dos ejes de variación. El ajuste por otro marcador no estima un efecto causal."""
from vf_pares import *
from vf_pep_persona import calc,rowstat,ze
def queries(z,B):
 A,H,C,G=bilinear(z,B)
 comps={'alta':L[4],'baja':-L[1],'media':.5*(L[4]-L[1]),'interaccion':L[4]+L[1]}
 for j,v in comps.items():yield j,A,v@C,v@z.K@v,z.n-8
 for j,u in enumerate(TERM):yield u,H,G[j],z.W[j,j],z.n-7
def joint(M,t,h,df,i,j):
 v=np.diag(M)
 a=v[i];b=v[j];c=M[i,j]
 u=a*b-c*c
 assert (u>0).all()
 val=(df-1)/(2*h)*(b*t[i]**2+a*t[j]**2-2*c*t[i]*t[j])/u
 assert (val>0).all()
 pv=stats.f.sf(val,2,df-1)
 return val,pv
def cond(M,t,h,df,i,j):
 u=M[i,j]/M[j,j]
 e=M[i,i]-u*M[i,j]
 s=np.sqrt(e/(df-1)*(h+t[j]**2/M[j,j]))
 b=t[i]-u*t[j]
 k=stats.t.ppf(.975,df-1)
 return dict(b=b,ee=s,li=b-k*s,ls=b+k*s,p=2*stats.t.sf(abs(b/s),df-1),gl=df-1,pendiente=u,r_residuo=M[i,j]/np.sqrt(M[i,i]*M[j,j]))
def test_cond(k):
 rng=np.random.default_rng(k)
 Z=np.c_[np.ones(100),rng.normal(size=(100,6))]
 E=rng.normal(size=(100,12))
 Y=Z@rng.normal(size=(7,12))+E+.8*E[:,0:1]
 K=np.linalg.inv(Z.T@Z)
 b=np.linalg.lstsq(Z,Y,rcond=None)[0];r=Y-Z@b
 M=r.T@r
 v=rng.normal(size=7)
 t=v@b;h=v@K@v
 i,j=np.triu_indices(12,k=1)
 fv,pv=joint(M,t,h,93,i,j)
 err=0
 for a,u,w in zip(fv,i,j):
  q=cond(M,t,h,93,u,w)
  X=np.c_[Z,Y[:,w]]
  b=np.linalg.lstsq(X,Y[:,u],rcond=None)[0]
  r=Y[:,u]-X@b
  s=np.sqrt(v@np.linalg.inv(X.T@X)[:7,:7]@v*(r@r)/92)
  e=np.linalg.solve(M[np.ix_([u,w],[u,w])],t[[u,w]])
  f=t[[u,w]]@e/h*92/2
  err=max(err,abs(q['ee']-s),abs(q['b']-v@b[:7]),abs(f-a)/max(1,f))
 assert err<1e-10
 return err
def scan(z,cols):
 names=cols.columns.to_numpy()
 B=cols.to_numpy()
 i,j=indices(names)
 chart=[];palls=[];offs=0
 for term,M,t,h,df in queries(z,B):
  for key in ['una','diferencia','suma','dos']:
   if key=='dos':val,p=joint(M,t,h,df,i,j)
   else:
    beta,var=(t,np.diag(M)) if key=='una'else(t[i]+t[j],norms(M,i,j,1))if key=='suma'else(t[i]-t[j],norms(M,i,j,-1))
    val=beta/np.sqrt(h*var/df)
    p=2*stats.t.sf(abs(val),df)
   palls.append(p)
   flag=np.isin(names,['CCK','VGF','SST','SCG2','SCG3','CHGB','TAC1','NPY'])
   ix=flag if key=='una'else(flag[i]&flag[j])
   ix[np.argsort(p)[:15]]=True
   a,b=(names[ix],'')if key=='una'else(names[i[ix]],names[j[ix]])
   frame=pd.DataFrame(dict(primera=a,segunda=b,prueba=key,term=term,estadistico=val[ix],p=p[ix],n_h=ix.size,orden=stats.rankdata(p,method='min')[ix],holm=holm(p)[ix],ind=np.flatnonzero(ix)+offs))
   chart.append(frame)
   offs+=len(p)
 chart=pd.concat(chart,ignore_index=True)
 p=np.concatenate(palls)
 assert len(p)==(409+3*83436)*6
 chart['holm_total']=holm(p)[chart['ind']]
 chart['n_total']=len(p)
 return chart.drop(columns='ind')
def hc(m,yy):
 rows=[]
 for t in ['alta','baja','interaccion','conjunta']:
  ix=selection(m,t)
  X,A=design(m,t)
  for a,b in [('VGF','CCK'),('CCK','VGF'),('VGF','SCG'),('CCK','SCG'),('balance','promedio'),('promedio','balance')]:
   v=yy.loc[ix,[a]].to_numpy()
   A1=np.c_[A,ze(yy.loc[ix,[b]]).to_numpy()]
   st=rowstat(v,*solve(X,A1,v))
   st['term']=t;st['variable']=a;st['ajusta']=b
   rows.append(st)
 q=pd.concat(rows,ignore_index=True);q['holm']=holm(q.p)
 return q
def axes(src,out):
 m,x,f,a,b=loadq(src)
 g,z,_=group_public(m,x,f,matrix(a,b))
 slots=pd.get_dummies(g,dtype=float).drop(columns=['*']).sort_index(axis=1)
 slots/=slots.sum(axis=0)
 w=slots[['VGF','CCK']].copy()
 w['balance']=w.VGF-w.CCK
 w['promedio']=.5*(w.VGF+w.CCK)
 w['SCG']=.5*(slots.SCG2+slots.SCG3)
 w['CCK_SCG']=w.CCK-w.SCG
 w['VGF_SCG']=w.VGF-w.SCG
 w['promedio_SCG']=w.promedio-w.SCG
 core=details(z,w.to_numpy(),w.columns)
 for name in ['b','li','ls']:core['porcentaje_'+name]=100*np.expm1(core[name]*np.log(2))
 measures=x.copy();measures.columns=f.codigo
 yy=measures.loc[:,w.index]@w
 s=hc(m,yy)
 rows=[]
 for term,M,t,h,df in queries(z,w.to_numpy()):
  for j,k in [('VGF','CCK'),('CCK','VGF'),('VGF','SCG'),('CCK','SCG'),('balance','promedio'),('promedio','balance')]:
   q=cond(M,t,h,df,w.columns.get_loc(j),w.columns.get_loc(k))
   rows.append(dict(term=term,variable=j,ajusta=k,**q))
 table=pd.DataFrame(rows)
 table['holm']=holm(table.p)
 rv=scan(z,slots)
 ctl=pd.DataFrame([dict(semilla=k,contrastes=66,error=test_cond(k))for k in range(20)])
 for nm,data in [('contrastes',core),('parcial',table),('barrido',rv),('lotes',s),('prueba',ctl)]:save0(data,out,'ejes_'+nm)
 return rv,table
if __name__=='__main__':
 v,s=axes([Path('fuentes'),Path('../resistencia19/literatura')],Path('res'))
 print(v.loc[v.primera.isin(['CCK','VGF'])&(v.segunda.isin(['VGF','']))&v.term.isin(['media','cogn_global_lv'])].to_string(index=False))
 print(s.loc[s.variable.isin(['VGF','CCK'])&s.term.isin(['media','cogn_global_lv'])].to_string(index=False))
