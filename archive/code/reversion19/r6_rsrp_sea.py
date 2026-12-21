from r6_rsrp_splice import *
from r6_pan_completo import load_all,PACK
from r6_pan_sea import ANAT,BASE_SEA,HT,V3,MULTI,massfit,join0,clin
from r6_pan_confusion import metadata
from sea_datos import COP_SEA
from r6_tres_sea import TRIO
HIT=NOBJ+TRIO+['cociente','nueve','comun','comun6','sin_dos','RSRP1_otros','RBM25','NRXN1','NRXN2','VGF','RPH3A','RPH3A_pre','pre','CYP1B1','TIA1','G3BP1','MACROD1','NOCT','SRSF7','SRSF11','MAPT','NPTX2','SYP']
HIT=list(dict.fromkeys(HIT))
def strength(x):
 y=splicing(x)
 y['cociente']=(x.HES4+x.RPH3A)/2-x.MID1IP1
 y['pre']=x[['SNAP25','SYP','RAB3A','STXBP1','SYT1']].mean(axis=1)
 y['RPH3A_pre']=x.RPH3A-y.pre
 return y[y.columns.intersection(HIT)]
def get_s(cl):
 data=load_all(cl)
 ds={};rows=[]
 for (a,tec),(q,x)in data.items():
  g=x.columns.intersection(RSET+REXTRA+RS+TRIO+['SNAP25','SYP','RAB3A','STXBP1','SYT1'])
  q=q.assign(tau_r=q.AT8/np.log(2)-np.log2(100.),am_r=q.placas/np.log(2)-np.log2(100.))
  h=strength(np.log2(x[g]+.5).sub(np.log2(q.suma_X/1.e6),axis=0))
  assert len(set(NOBJ)-set(h))==0
  for v in x[g]:rows.append(dict(clase=cl,region=a,tec=tec,gen=v,n=len(x),nuc=int(q.n.sum()),mediana=x[v].median(),detectan=int(x[v].gt(0).sum())))
  ds[a,tec]=q,h
 for a,b,tt in [('MTG','DFC',V3),('MTG','DFC',MULTI),('ITG','STG',HT),('ITG','V1C',HT)]:
  if (a,tt)not in ds or (b,tt)not in ds:continue
  q,y=ds[a,tt];r,v=ds[b,tt]
  idx=q.index.intersection(r.index)
  for s,ch in [(1,'+'),(-1,'-')]:
   ds[a+ch+b,tt]=(q.loc[idx]+s*r.loc[idx])/(1+(s==1)),(y.loc[idx]+s*v.loc[idx])/(1+(s==1))
 return ds,rows
def regressall(cl):
 ds,cov=get_s(cl)
 out=[]
 for (area,tec),(q,v) in ds.items():
  if len(q)<18:continue
  d=join0(q.join(v)).join(metadata())
  base=['edad','mujer']if '-'not in area else []
  extra=base+['prof'];quality=['balance','rinlocal','ln','exon']
  tests=[('tau_r','base',extra),('tau_r','calidad',extra+quality),('nAT8','base',extra),('tau_r','placa',extra+['am_r'])]
  if '-'not in area:
   tests.extend([('braak','base',extra),('braak','calidad',extra+quality),('inferior','focal',BASE_SEA+['derecho','fuera_ITG']),('cortical','lesion',BASE_SEA+['derecho']),('cortical','calidad',BASE_SEA+['derecho']+['prof']+quality),('cortical','tau',BASE_SEA+['derecho','tau_r','prof'])])
   for y in ['memoria','casi']:
    tests+= [(y,'principal',ANAT),(y,'ACT',ANAT),(y,'solo',base),(y,'lesion',BASE_SEA),(y,'mas',ANAT+['prof']+quality)]
  if cl!='L23-IT':
   tests=[(z,m,f)for z,m,f in tests if m in ['base','lesion','principal']]
  for y,k,c in tests:
   a=d
   if y in ['memoria','casi']:
    if k in ['principal','mas']:a=d[d.con_mri]
    elif k=='lesion':a=d[d.estudio]
    else:a=d[d.act==1]
   controls=[i for i in c if a[i].std()>1e-8]
   cols=[j for j in v if a[j].std()>1e-8]
   if not cols:continue
   u=massfit(a,cols,y,controls,invert=y not in ['memoria','casi','inferior','cortical'])
   if len(u):
    out.append(u.assign(clase=cl,area=area,tec=tec,y=y,modelo=k))
 return pd.concat(out,ignore_index=True),cov
def runit():
 rows=[];cov=[]
 for cl in ['L23-IT','L4-IT','L5-IT','L6-IT','Sst','Pvalb','Vip','Lamp5','Pax6','Sncg']:
  t,c=regressall(cl);rows.append(t);cov.extend(c);print(cl,len(t),flush=True)
 a=pd.concat(rows,ignore_index=True);a['q_all']=bh(a.p.fillna(1.))
 core=a.clase.eq('L23-IT')&a.senal.isin(NOBJ)
 u=(a.area.eq('MTG+DFC')&a.tec.eq(V3)&((a.y.eq('memoria')&a.modelo.eq('principal'))|(a.y.eq('cortical')&a.modelo.eq('lesion'))|(a.y.isin(['tau_r','braak'])&a.modelo.eq('base'))))
 w=(a.area.isin(['ITG','ITG-STG'])&a.y.eq('tau_r')&a.modelo.eq('base'))
 a['principal']=core&(u|w)
 assert a.principal.sum()==60
 sel=a[a.principal];a.loc[a.principal,'holm60']=holm(sel.p);a.loc[a.principal,'q60']=bh(sel.p)
 a['q_grupo']=a.groupby(['clase','area','tec','y','modelo']).p.transform(bh)
 save(a,'r6_rsrp_sea');save(cov,'r6_rsrp_sea_cobertura')
 print(report(a[a.principal].nsmallest(10,'p'),'area y senal n r r_rangos p holm60 q60',5))
 print(report(a[a.principal&a.senal.isin(['RSRP1',RL])],'area y senal n r r_rangos p mejora',4))
if __name__=='__main__':runit()
