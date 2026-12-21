from estadistica import *
def run():
 a=read(R/'zona_individual.tsv')
 alpha=[]
 for typ in ['Sst','Vip','Pvalb']:
  for source in ['modelo','atlas']:
   z=a[(a.tipo==typ)&(a.ajuste==source)&a['main']&a.ok]
   c=z[z.region=='MTG'].set_index('id');b=z[z.region=='DFC'].set_index('id')
   shared=c.index.intersection(b.index)
   x=c.loc[shared];y=b.loc[shared];ph=P.loc[shared];h=ph[AGE+Q]
   local=pd.concat([x[['lg_t','lg_a']],y[['lg_t','lg_a']].add_suffix('_2')],axis=1)
   dep=pd.concat([x[['log_UMI','mito','dbl']],y[['log_UMI','mito','dbl']].add_suffix('_2')],axis=1)
   pool={'cruda':h[[]],'calidad':h,'local':pd.concat([ph[AGE],local],axis=1),'tejido':pd.concat([h,local],axis=1),'profundidad':pd.concat([h,local,dep],axis=1),'incluye_lesiones':pd.concat([h,local,dep,ph[CO+['braak','cerad','APOE4']]],axis=1)}
   for ajuste,w in pool.items():
    for key in ['deteccion','SSTpm','fraccion','log_UMI']:
     if key=='log_UMI' and ajuste in ['profundidad','incluye_lesiones']:continue
     dat=family(x[key],y[[key]],w,9999,342)
     dat['ajuste']=ajuste;dat['clase']=typ;dat['origen']=source;alpha.append(dat)
   # Cómo varía la señal media de ambas áreas con tau media, calidad y lesiones.
   mean_z=(x.deteccion+y.deteccion)*.5
   one=pd.DataFrame({'tau_media':(x.lg_t+y.lg_t)*.5,'ab_media':(x.lg_a+y.lg_a)*.5,'profundidad_media':(x.log_UMI+y.log_UMI)*.5,'mito_media':(x.mito+y.mito)*.5,'doble_media':(x.dbl+y.dbl)*.5})
   one=one.join(ph[AGE+Q+CO+['adnc','braak','cerad','APOE4','neun']])
   for lab,cov in [('base',AGE),('calidad',AGE+Q),('prof',AGE+Q+['profundidad_media','mito_media','doble_media'])]:
    v=one.drop(columns=cov)
    u=family(mean_z,v,one[cov],19999,865);u['ajuste']='factores_'+lab;u['clase']=typ;u['origen']=source;alpha.append(u)
 out=pd.concat(alpha);out['q_total']=bh(out.p_perm)
 save(out,'zona_compartida')
 u=out[(out.origen=='modelo')&(out.clase=='Sst')&((out.tipo=='deteccion')|out.ajuste.eq('factores_base')|out.tipo.eq('tau_media'))]
 print(u[['ajuste','tipo','n','r','inf','sup','p_perm','p_max','q_total']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':run()
