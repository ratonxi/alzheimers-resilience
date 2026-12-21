from r6_nuevas_paneles import *
from r6_tres_sea import trio,TRIO,SIGN
PRIMARY={'297004':('MTG','AD','control'),**comparisons}
def one(k,q,x,mode,a,grp,ref,cut,how=(9,)):
 d,z,low=rowset(q,x,list(how),a,mode,cut,[grp,ref])
 if min(d.dx.value_counts())<2 or d.dx.nunique()<2 or len(d)<6:return []
 assert all(j in z[9] for j in TRIO)
 y=trio(z[9])
 uk=k=='297004'
 primary=(a,grp,ref)==PRIMARY[k] and (mode=='autor' if uk else mode=='modelo')and len(how)==1
 rows=[]
 for target in ['dx','tau'] if uk else ['dx']:
  if uk:
   u,cc=design(d,list(how),target)
   s=y.loc[u.index]
   perm=None
  else:
   u=d.assign(x=d.dx.eq(grp).astype(float),dep_r=d.dep.rank())
   cc=['dep_r']
   perm=ptab(d,y,grp,True).set_index('senal')
   s=y
  for g,sig in zip(s,[-1.,-1.,1.,-1.,-1.]):
   w=u.assign(signal=s[g]);n1=int(w.dx.eq(grp).sum());n0=len(w)-n1
   props=dict(serie=k,area=a,grupo=grp,ref=ref,modo=mode,corte=cut,comunes=len(how),variable=target,senal=g,previsto=sig,n1=n1,n0=n0,
              principal=primary and target=='dx' and g!='media',mediana=low[9][g]if g in TRIO else low[9][TRIO].min())
   try:r=regress(w,'x','signal',cc)
   except AssertionError:continue
   if not uk:
    v=perm.loc[g];assert np.isclose(v.b,r['b'])
    props.update(p_perm=v.p,exacto=v.enumerada,r_rango=v.r,B=v.B)
   else:
    t=fit(d,list(how),y[g],target)
    assert np.isclose(t['b'],r['b'])
   rows.append(dict(**props,**r,p0=r['p'] if uk else v.p,favor_direccion=int(r['b']*sig>0),cambio=100*np.expm1(r['b']*np.log(2))))
 return rows
def runtrio():
 out=[]
 for k in PRIMARY:
  q,x=load(k)
  sets=[PRIMARY[k]]
  if k=='Rexach':sets=[(a,b,c)for a,b,c in plan(k)if '-'not in a]
  if k=='222494':sets=list(plan(k))
  for a,grp,ref in sets:
   for m in ['autor','alternativa','modelo'] if k=='297004'else ['modelo']:
    for how in [(9,),(0,1,9)]:
     out.extend(one(k,q,x,m,a,grp,ref,10 if k=='297004'else 5,how))
 d=pd.DataFrame(out)
 t=d[d.principal]
 assert len(t)==20
 d.loc[t.index,'holm20']=holm(t.p0)
 d['q_todas']=bh(d.p0)
 save(d,'r6_tres_otras')
 print(report(d[d.principal],'serie senal n1 n0 mediana b cambio p p0 holm20 favor_direccion',4))
 print(report(d[d.serie.eq('Rexach')&d.comunes.eq(1)&d.area.eq('INS')&d.senal.eq('cociente')],'grupo ref n1 n0 b p p0',4))
if __name__=='__main__':runtrio()
