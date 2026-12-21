from r6_pan_sea import *
from r6_pan_confusion import metadata,TISS
TRIO=['HES4','RPH3A','MID1IP1']
SIGN=[1.,1.,-1.]
def trio(y):
 out=y[TRIO].copy()
 out['media']=(out@SIGN)/3.
 out['cociente']=out[TRIO]@[.5,.5,-1.]
 return out
def observed(z,cl='L23-IT',which=1):
 data={}
 for (area,tec) in z:
  q,y=value({cl:z},area,tec,cl,which)
  data[area,tec]=q,trio(y)
 for a,b,tt,s in [('MTG','DFC',V3,1),('MTG','DFC',MULTI,1),('ITG','STG',HT,-1)]:
  if (a,tt) not in data or (b,tt) not in data:continue
  q,y=data[a,tt];r,v=data[b,tt]
  idx=q.index.intersection(r.index)
  data[a+('+' if s==1 else '-')+b,tt]=(q.loc[idx]+s*r.loc[idx])/(1+(s==1)),(y.loc[idx]+s*v.loc[idx])/(1+(s==1))
 return data
def work():
 z=prepare('L23-IT',TRIO)
 rows=[];stats0=[]
 for how,lab in [(1,'directa'),(2,'subtipo')]:
  for (a,tec),(q,y) in observed(z,which=how).items():
   d=join0(q.join(y)).join(metadata())
   cohort=d.con_mri
   qc=['prof9','balance','rinlocal','ln']
   for key,sel,cc,ys in [
    ('principal',cohort,ANAT,['memoria','casi']),
    ('sin_SA',cohort & d.sa.eq(0),ANAT,['memoria','casi']),
    ('prof',cohort,ANAT+['prof9'],['memoria','casi']),
    ('calidad',cohort,ANAT+qc,['memoria','casi']),
    ('tejido',cohort,ANAT+TISS,['memoria','casi']),
    ('sin_anat',d.estudio,BASE_SEA,['memoria','casi']),
    ('ACT',d.act.eq(1),ANAT,['memoria','casi']),
    ('ACT_solo',d.act.eq(1),['edad','mujer'],['memoria','casi']),
    ('histologia',d.edad.notna(),(['edad','mujer']if '-' not in a else [])+['prof9'],['tau_r','braak']),
    ('dominios',cohort,ANAT,['ejecutiva','espacial','lenguaje'])]:
    for v in ys:
     if '-' in a and v=='braak':continue
     s=d[sel].dropna(subset=[v]).copy()
     ctrl=[c for c in cc if s[c].std()>1.e-10]
     if len(s)<len(ctrl)+6:continue
     r=massfit(s,list(y),v,ctrl,invert=v in ['tau_r','braak'])
     if len(r):
      assert len(r)==5
      rows.append(r.assign(region=a,tecnica=tec,variable=v,modelo=key,escala=lab))
 for (a,tec),(q,y,h,raw) in z.items():
  for g in TRIO:
   x=clin().loc[q.index,['con_mri']]
   for k,idx in [('todos',q.index),('mri',x.index[x.con_mri])]:
    c=raw.loc[idx,g]
    stats0.append(dict(region=a,tecnica=tec,senal=g,grupo=k,n=len(c),nuc=q.loc[idx,'n'].sum(),mediana=c.median(),detecta=int((c>0).sum()),p10=c.quantile(.1),p90=c.quantile(.9),total=c.sum()))
 out=pd.concat(rows,ignore_index=True)
 out['principal']=out.region.eq('MTG+DFC') & out.tecnica.eq(V3) & out.modelo.eq('principal') & out.variable.eq('memoria') & out.escala.eq('directa')
 out['holm5']=out.groupby(['region','tecnica','modelo','variable','escala']).p.transform(holm)
 out['q_todas']=bh(out.p)
 sel=out[out.principal]
 assert len(sel)==5
 old=tab('r6_pan_seattle_principal')
 m=sel.merge(old[old.variable.eq('memoria') & old.clase.eq('L23-IT')],on='senal')
 assert len(m)==3 and np.allclose(m.b_x,m.b_y) and np.allclose(m.p_x,m.p_y)
 save(out,'r6_tres_sea')
 save(pd.DataFrame(stats0),'r6_tres_sea_cobertura')
 print(report(sel,'senal n b li ls r p holm5 omite_min omite_max mejora r_rangos p_rangos',4))
 print(report(out[out.modelo.eq('principal')&out.variable.eq('casi')&out.escala.eq('directa')&out.region.eq('MTG+DFC')&out.tecnica.eq(V3)],'senal n b r p holm5 mejora',4))
 print(len(out),out.q_todas.min())
if __name__=='__main__':work()
