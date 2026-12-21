from r6_pan_local import *
from sea_datos import xdata,remap,COP_SEA,CORT
from functools import lru_cache
@lru_cache(None)
def metadata():
 d=xdata('sea-ad_cohort_donor_metadata_072524.xlsx')
 x=remap(pd.DataFrame(d[1:],columns=d[0]).set_index('Donor ID'))
 q=pd.DataFrame(dict(sa=x['Severely Affected Donor'].eq('Y').astype(int)))
 assert q.sa.sum()==11
 y=xdata('sea-ad_global_and_local_cps_050126.xlsx',1)
 p=pd.DataFrame(y[1:],columns=y[0])
 h=p.groupby('Donor ID')[['CPS_Global','CPS_Global_ABeta','CPS_Global_pTau']]
 assert h.nunique().max().max()==1
 q=q.join(remap(h.first().astype(float)))
 for j in ['CPS_Local','CPS_Local_ABeta','CPS_Local_pTau']:
  q=q.join(remap(p.pivot(index='Donor ID',columns='Brain Region',values=j).astype(float)).add_prefix(j+'_'))
 raw=xdata('sea-ad_cohort_harmonized_cognitive_scores_20241213.xlsx')
 f=pd.DataFrame(raw[1:],columns=raw[0])
 calc=remap(f.groupby('Donor ID')[['slope_zmem0','slope_zcasi_irt0']].first().apply(pd.to_numeric,errors='coerce'))
 for col,nm in [('memoria','slope_zmem0'),('casi','slope_zcasi_irt0')]:
  assert np.allclose(clin().loc[calc.index,col],calc[nm],equal_nan=True,atol=1.e-7)
 return q
def frame(ds,h,a,b,tech):
 u,v=dual(ds[h,a,tech],ds[h,b,tech])
 x=join0(u).join(metadata())
 for var in ['CPS_Local_pTau','CPS_Local_ABeta','CPS_Local']:
  x[var]=(x[var+'_'+a]+x[var+'_'+b])/2
 x['missph']=x.ph.lt(6).astype(int);x['missrin']=x.rin.lt(6).astype(int)
 x['no_sa']=x.sa.eq(0);x['ad3']=x.adnc.eq(3);x['act0']=x.act.eq(1)
 x['int_alta']=x.adnc.ge(2)
 return x
CC=['edad','mujer']+DP
TISS=['ph','rin','pmi']
TAGS=['braak','area_ln','AT8_n']
OTHER=['CPS_Global_pTau','CPS_Global_ABeta','CPS_Global','CPS_Local_pTau','CPS_Local_ABeta','CPS_Local','am_r']
def subset(x):
 yield 'toda',x
 yield 'ACT',x[x.act0]
 yield 'sinSA',x[x.no_sa]
 yield 'ACT_sinSA',x[x.no_sa&x.act0]
 yield 'AD3',x[x.ad3]
 yield 'AD3_sinSA',x[x.ad3&x.no_sa]
 yield 'calidad',x[(x.rin>=6)&(x.ph>=6)]
 yield 'baja_media',x[~x.ad3]
 yield 'intermedia_alta',x[x.int_alta]
def runreg(q,x,y,c):
 cc=[j for j in dict.fromkeys(c) if j not in [x,y]and q[j].std()>1.e-10]
 if len(q)<len(cc)+10 or q[x].std()<1e-10 or q[y].std()<1e-10:return
 try:o=regress(q,x,y,cc)
 except (AssertionError,np.linalg.LinAlgError,ValueError):return
 if o['n']<len(cc)+8:return
 return o|dict(controles='+'.join(cc))
def pathos(x,extra):
 l=[]
 for typ,d in subset(x):
  if len(d)<16:continue
  for s in ['todos','sin','abajo','arriba','I2-E','L23-IT','Pvalb','Sst'] if extra else ['todos','sin']:
   specific=extra and s in ['todos','sin']
   models=[('base',CC),('pH_RIN_PMI',CC+['act']+TISS)]
   if specific:
    models+=[('ninguno',[]),('solo_prof',DP),('procedencia',CC+['act']),('sa',CC+['act','sa']),('pH',CC+['act','ph']),('rin',CC+['act','rin']),('pmi',CC+['act','pmi']),('libreria',CC+['act']+QUALITY),('completo',CC+TISS+['act']+QUALITY),('completo_sa',CC+TISS+['act','sa']+QUALITY),('placas',CC+['act','am_r']+TISS),('otras',CC+TISS+['act']+COP_SEA)]
   for lab,c in models:
    for var in TAGS+(OTHER if lab in ['base','pH_RIN_PMI','completo','completo_sa'] else []):
     v=runreg(d,var,s,c)
     if v:l.append(dict(muestra=typ,gen=s,modelo=lab,x=var,**v))
 return l
def cognition(x,extra):
 l=[]
 for group,ds in [('act',x[x.act0]),('act_mri',x[x.act0&x.inferior.notna()]),('estudio',x[x.estudio]),('resonancia',x[x.con_mri]),('act_sinSA',x[x.act0&x.no_sa]),('res_sinSA',x[x.con_mri&x.no_sa]),('toda',x)]:
  covs=[('edad',['edad','mujer']),('anat',ANAT),('calidad',ANAT+TISS+DP)]
  if extra:covs+=[('ninguno',[]),('basico',BASE_SEA),('corteza',CORT),('histologia',ANAT+['area_ln','am_r','AT8_n']),('lesiones',ANAT+COP_SEA),('estudios',ANAT+['estudios','anos_visitas']),('procedencia',ANAT+['act','sa']),('sa',ANAT+['sa']),('todas',ANAT+COP_SEA+TISS+DP)]
  for label,c in covs:
   for y in ['memoria','casi','ejecutiva','espacial','lenguaje','demencia'] if group!='toda' else ['demencia']:
    for g in ['todos','sin'] if extra else ['todos']:
     v=runreg(ds,g,y,c)
     if v:l.append(dict(muestra=group,modelo=label,y=y,x=g,**v))
 return l
def quality(x):
 out=[]
 for label,d in subset(x):
  if len(d)<16:continue
  for var in TISS+QUALITY+['act','sa','pmi','adnc','APOE4','ln','ph','mujer','edad','demencia','visitas','anos_visitas','estudios']+DP:
   for t in TAGS+['todos','sin','CPS_Global_pTau','memoria','casi']:
    for model,cc in [('simple',[]),('principal',CC),('patologia',CC+['area_ln','AT8_n'])]:
     v=runreg(d,var,t,cc)
     if v:out.append(dict(muestra=label,modelo=model,x=var,y=t,**v))
 return pd.DataFrame(out).drop_duplicates(['muestra','modelo','x','y'])
def describe(x):
 a=[]
 for nm,s in subset(x):
  for col in ['ph','rin','pmi','edad','act','adnc','demencia','sa','area_ln','AT8_n','braak','todos','memoria','casi']:
   y=s[col]
   a.append(dict(muestra=nm,variable=col,n=len(s),disponible=y.count(),media=y.mean(),sd=y.std(),p25=y.quantile(.25),p75=y.quantile(.75)))
 return a
def main():
 ds,t,z=coredata();del z
 rows=[];mem=[];qual=[];means=[]
 for i,j,tech in PAIR:
  if i not in ['MTG','ITG']or j=='V1C' or tech==MULTI:continue
  for k in [1,2]:
   x=frame(ds,k,i,j,tech)
   info=dict(par=i+'-'+j,tecnica=tech,subtipo=k-1)
   more=k==1 and i=='MTG'
   rows+=[info|r for r in pathos(x,more)]
   mem+=[info|r for r in cognition(x,more)]
   if k==1:
    qual.append(quality(x).assign(**info));means+=[info|r for r in describe(x)]
   print(i,j,k,len(rows),flush=True)
 f=pd.DataFrame(rows);g=pd.DataFrame(mem);h=pd.concat(qual,ignore_index=True)
 mask=f['par'].eq('MTG-DFC')&f.subtipo.eq(0)&f.gen.eq('todos')&f.x.isin(TAGS)&f.muestra.isin(['toda','ACT'])&f.modelo.eq('pH_RIN_PMI')
 assert mask.sum()==6
 f.loc[mask,'holm6']=holm(f.loc[mask,'p'])
 for name,q in [('tejido',f),('memoria',g),('calidad',h)]:
  q['q_todas']=bh(q.p.fillna(1))
  save(q,'r6_pan_conf_'+name)
 save(means,'r6_pan_conf_muestras')
 print(report(f[mask],'muestra x n b li ls r p holm6 mejora',6),flush=True)
if __name__=='__main__':main()
