from sea_test import *
def controls():
 m=clin();d=data();todas=data(method=None,allrows=True)
 score=MAIN+['sinapsis','ampas','temprana_sinm','tardia_sinm','tardia_comun','MYO5A','MYH10','MYH9','MYO5B','DLG4','NRN1','VGF','NPTX2','NADK2','LRP1','WWC1','NMNAT2','NAMPT','SARM1']
 rows=[]
 for x in MAIN+list(LSET):
  z=m if x in LSET else d
  for setting,base,cond in [
   ('clinica',BASE_SEA,'estudio'),('clinica_mismos',BASE_SEA,'con_mri'),('cortical',CORT,'con_mri'),
   ('calidad',ANAT+['pmi','ph','rin'],'con_mri'),('edad_estudios',ANAT+['estudios'],'con_mri'),('lesiones',ANAT+COP_SEA,'con_mri'),('anatomia',ANAT+['medio','hipocampo'],'con_mri'),
   ('tau_local',ANAT+['AT8_MTG'],'con_mri'),('tau_ITG',ANAT+['AT8_ITG'],'con_mri'),('amiloide',ANAT+['ab42g','ab42r'],'con_mri'),
   ('fuera_ITG',BASE_SEA+['derecho','fuera_ITG','inferior'],'con_mri')]:
   f=z[z[cond]]
   rows.append(model(f,x,adj=base,setting=setting))
  f=z[z.con_mri]
  for y in ['casi','lenguaje','ejecutiva','espacial']:
   rows.append(model(f,x,y=y,setting='otro_resultado'))
  if x in MAIN:
   for label,extra in [('profundidad',['prof','ln']),('cantidad',['sinapsis']),('otras_placas',['AT8_MTG','placas_MTG'])]:
    rows.append(model(f,x,adj=ANAT+extra,setting=label))
   rows.append(model(todas[todas.con_mri],x,adj=ANAT+['fraccion_multi'],setting='incluye_multi'))
 tab0=pd.DataFrame(rows);tab0['q_sens']=bh(tab0.p);save(tab0,'sea_sensibilidad')
 rows=[];cross=[];checks=[]
 for file in CLASSES:
  z=data(file)
  if z is None:continue
  checks.append(dict(clase=file,n=len(z),n_mem=int(z.con_mri.sum()),nucleos=z.n.sum(),mediana=z.n.median(),**z.attrs))
  for x in score:
   if x not in z or not np.isfinite(z[x]).all():continue
   w=z[z.con_mri]
   if len(w)>=25:
    row=model(w,x,meta={'clase':file})
    rows.append(row)
   for y,adj in [('pr',['tr','pg']),('pg',['tg','pr']),('AT8_MTG',[]),('NeuN_MTG',[]),('ab42r',['ab42g']),('placas_MTG',[])]:
    ad=['edad','mujer','pmi','rin','ph','prof']+adj
    f=z[[x,y]+ad].dropna()
    if len(f)<30:continue
    r=prueba(z,x,y,ad)
    cross.append(dict(clase=file,senal=x,resultado=y,**r))
  print(file,len(z),flush=True)
 save(checks,'sea_cobertura')
 for rows_,name in [(rows,'memoria'),(cross,'local')]:
  s=pd.DataFrame(rows_);s['q_global']=bh(s.p)
  m0=s.loc[s.senal.isin(MAIN)].copy()
  s.loc[m0.index,'q_tres']=bh(m0.p)
  save(s,'sea_clases_'+name)
  print(report(s.nsmallest(4,'p'),'clase senal resultado n r p q_global q_tres',6))
if __name__=='__main__':controls()
