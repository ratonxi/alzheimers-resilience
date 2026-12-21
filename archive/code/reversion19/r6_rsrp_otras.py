from r6_rsrp1 import RSET,REXTRA,NOBJ,NR,RL,scores8
from r6_tres_otras import *
def ones(k,q,x,a,grp,ref,cl,m,cut,main):
 u,z,lo=rowset(q,x,[cl],a,m,cut,[grp,ref])
 if len(u)<6 or u.dx.nunique()<2 or min(u.dx.value_counts())<2:return []
 s=scores8(z[cl]);low=lo[cl];rows=[]
 vals=s.loc[:,s.std().gt(1e-10)]
 if len(vals.columns)<3:return []
 for target in ['dx','tau']if k=='297004'else ['dx']:
  if k=='297004':
   d,cc=design(u,[cl],target)
   if d is None:continue
   v=vals.loc[d.index]
  else:
   d=u.assign(x=u.dx.eq(grp).astype(float),dep_r=u.dep.rank())
   cc=['dep_r'];v=vals
   perm=ptab(d,v,grp,True)
   if perm is None:continue
   perm=perm.set_index('senal')
  nr=int(d.dx.eq(grp).sum())
  for g in v:
   ns=['RSRP1','LONP1']if g==RL else ['NRXN3','NRXN2','NRXN1']if g==NR else[g]
   a0=d.assign(y=v[g])
   try:r=regress(a0,'x','y',cc)
   except AssertionError:continue
   extra={}
   if k!='297004':
    assert np.isclose(r['b'],perm.loc[g].b)
    extra=dict(pp=perm.loc[g].p,rr=perm.loc[g].r,B=perm.loc[g].B)
   p=extra.get('pp',r['p'])
   rows.append(dict(serie=k,area=a,grupo=grp,ref=ref,cl=cl,modo=m,corte=cut,variable=target,senal=g,previsto=int(g in NOBJ),n1=nr,n0=len(v)-nr,mediana=low[ns].min(),
    principal=main and cl==9 and target=='dx' and g in NOBJ,**r,**extra,**scale(r,np.log(2.)),p0=p))
 return rows
def more():
 out=[]
 for k in PRIMARY:
  q,x=load(k,allg=True)
  x=x[x.columns.intersection(RSET+REXTRA)]
  cases=[PRIMARY[k]]
  if k in ['Rexach','222494','243292']:cases=[(a,b,c)for a,b,c in plan(k)if '-'not in a]
  for a,grp,ref in cases:
   for m in ['autor','alternativa','modelo'] if k=='297004'else ['modelo']:
    for cl in [9,0,1]:
     if cl!=9 and (a,grp,ref)!=PRIMARY[k]:continue
     first=(a,grp,ref)==PRIMARY[k]and(k!='297004'or m=='autor')
     out+=ones(k,q,x,a,grp,ref,cl,m,10 if k=='297004'else 5,first)
  print(k,len(out),flush=True)
 a=pd.DataFrame(out)
 t=a[a.principal];assert not t.duplicated(['serie','senal']).any() and len(t)<=50
 a.loc[t.index,'holm50']=holm(np.r_[t.p0,np.ones(50-len(t))])[:len(t)]
 a['q_all']=bh(a.p0)
 save(a,'r6_rsrp_otras')
 print(report(a[a.principal&a.senal.isin(['RSRP1','RMDN2','LONP1',NR,RL])],'serie senal mediana n n1 cambio p0 holm50',4))
 print(report(a[a.principal].nsmallest(4,'p0'),'serie senal n cambio p0 holm50',5))
if __name__=='__main__':more()
