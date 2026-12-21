from analisis import *
def molecular():
 rows=[];genes=[];meta=[]
 for coh in ['seattle','mount','kentucky']:
  d=read(coh)
  if coh=='seattle':
   cols=[p+'_'+r for p in ['tau','ab'] for r in ['MTG','HIP','DFC','STG']]
   d[cols]=np.log1p(d[cols]);d['profundidad']=np.log(d.umis)
   cov=age+['estudios','braak','thal','cerad']+cols+['late','lewy','microinfartos','arteriolas','caa','rin','pmi','profundidad']
   y='casi'
  elif coh=='mount':
   d['negCDR']=-d.cdr; y='negCDR';cov=age+['braak','placas','ovillos','pmi','ph']
  else:
   cov=age+['braak','nft','pmi'];y='mmse'
  for name,gg in [('vesiculas',pre),('receptores',post)]:
   keys=[g for g in gg if g in d.columns]
   X=d[keys].to_numpy(float)
   d[name]=std(X,np.arange(len(d))).mean(axis=1)
   C=des(d,cov);r,p=partial(d[y],d[name],C)
   df=len(d)-np.linalg.matrix_rank(C)-1
   lo,hi=ci(r,df)
   row=dict(cohorte=coh,indicador=y,panel=name,n=len(d),ng=len(keys),r=r,p=p,lo=lo,hi=hi,covariables=' '.join(cov),genes=' '.join(keys))
   rows.append(row)
   for g in keys:
    rg,pg=partial(d[y],d[g],C)
    genes.append(dict(cohorte=coh,panel=name,gen=g,n=len(d),r=rg,p=pg))
   if coh=='seattle':
    for k in ['casi','memoria']:
     for group in [cov,age+['estudios','braak','thal','cerad'],age+['estudios','braak','thal','cerad','rin','pmi','profundidad']]:
      rr,pp=partial(d[k],d[name],des(d,group))
      meta.append(dict(cohorte=coh,panel=name,indicador=k,ajustes=len(group),r=rr,p=pp))
 rows=pd.DataFrame(rows);rows['holm']=adjust(rows.p)
 genes=pd.DataFrame(genes);genes['holm']=adjust(genes.p)
 write(rows,'paneles');write(genes,'genes');write(meta,'paneles_sensibilidad')
 print(rows[['cohorte','panel','n','ng','r','lo','hi','p','holm']].round(3).to_string(index=False))
 print(genes.nsmallest(3,'p').round(3))
if __name__=='__main__':molecular()
