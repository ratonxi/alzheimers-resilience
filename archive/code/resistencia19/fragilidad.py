from estadistica import *
from programas import *
def main():
 parts=read(R/'partes_valores_ARN.tsv')
 s=parts[(parts.grupo=='RNA_pred')&(parts.tipo=='Sst')].set_index('id')
 a=parts[(parts.grupo=='RNA_atlas')&(parts.tipo=='Sst')].set_index('id')
 f=pd.DataFrame(index=s.index)
 f['fraccion']=np.log(s.f)
 f['deteccion']=np.log(s.detection)
 f['SST_total']=np.log(s.relative)
 f['producto']=f.fraccion+f.deteccion
 f['atlas']=np.log(a.f)
 f['atlas_ambos']=odds(mtg)
 f['inhibidoras']=odds(mtg,'Sst','I')
 f['excitadoras']=np.log((mtg.Sst+.5)/(mtg.E+.5))
 f['Pvalb']=np.log((mtg.Sst+.5)/(mtg.Pvalb+.5))
 f['Vip']=np.log((mtg.Sst+.5)/(mtg.Vip+.5))
 f['absoluta']=np.log(s.nt)
 f['absoluta_todas']=np.log(mtg.Sst+.5)
 for key in ['ATAC','densidad_capas','fraccion_tejido']:
  f[key]=read(R/('valores_'+key+'.tsv')).set_index('id').Sst
 f['depth']=np.log(s.meanumi);f['nuc']=np.log(s.den);f['inh']=np.log((mtg.I+.5)/(mtg.E+.5))
 f['localTau']=np.log(P.tau_MTG+.01);f['localAb']=np.log(P.ab_MTG+.01)
 f['proporcionL23']=odds(mtg,'L2/3 IT')
 f['proporcionL4']=odds(mtg,'L4 IT')
 f['selec']=s.n4/s.nt
 f=f.join(P);out=[]
 print('datos',f.loc[ids,BASE+CO+Q+['neun','memoria','ejecutiva','lenguaje','espacial','estudios']].count().to_dict())
 def emit(lab,target,feature,adjust,subset=ids,rank=False):
  tt=f.loc[f.index.intersection(subset),[target,feature]+adjust].dropna()
  if len(tt)<max(9,len(adjust)+6):return
  if rank:tt=tt.rank()
  y=tt[target];x=tt[feature];c=tt[adjust]
  est=family(y,tt[[feature]],c,9999,487101).iloc[0]
  if not np.isfinite(est.r):return
  n,r,p,lo,hi,b=pr(x,y,c,True)
  assert abs(est.r-r)<1e-6
  h,df=proj(c)
  v=h@x.values;t=h@y.values
  resid=t-v*(v@t)/(v@v);lever=np.diag(h)-v**2/(v@v)
  se=np.sqrt(((v*resid/np.maximum(lever,1e-9))**2).sum())/(v@v)
  robust=2*stats.t.sf(abs(b/se),df-1)
  out.append([lab,target,feature,','.join(adjust),n,df-1,r,lo,hi,b,p,est.p_perm,robust,est.min_sin,est.max_sin])
 for target in ['casi','memoria','ejecutiva','lenguaje','espacial']:
  for key in ['fraccion','deteccion']:
   other=['deteccion'] if key=='fraccion' else ['fraccion']
   emit('mutuo',target,key,BASE+other)
   emit('separado',target,key,BASE)
   if target!='casi':continue
   for lab,extra in [('calidad',Q),('copatologia',CO),('tau_local',['localTau','localAb']),('ampliado',CO+Q+['localTau','localAb','estudios']),('seguimiento',['visitas','anos_visitas','estudios']),('captura',['nuc','depth','selec']),('capas',['proporcionL23','proporcionL4']),('inhibicion',['inh']),('neun',['neun']),('apoe',['APOE4']),('vascular',['arteriolas','caa'])]:
    emit(lab,target,key,BASE+other+extra)
   emit('rangos',target,key,BASE+other,rank=True)
   emit('todos_ACT',target,key,BASE+other,subset=P.index[P.act.eq(1)])
   emit('ADNC_alto',target,key,BASE+other,subset=ids[P.loc[ids,'adnc']==3])
   emit('sin_Lewy',target,key,BASE+other,subset=ids[P.loc[ids,'lewy']==0])
   emit('sin_LATE',target,key,BASE+other,subset=ids[P.loc[ids,'late']==0])
   emit('sin_microinfartos',target,key,BASE+other,subset=ids[P.loc[ids,'microinfartos']==0])
 for key in ['producto','SST_total','atlas','atlas_ambos','inhibidoras','excitadoras','Pvalb','Vip','absoluta','absoluta_todas','ATAC','densidad_capas','fraccion_tejido','nuc','depth','inh']:
  emit('alternativa','casi',key,BASE)
  if key in ['absoluta','absoluta_todas','atlas_ambos','inhibidoras','ATAC','SST_total']:
   emit('alternativa_aj','casi',key,BASE+['nuc','depth'])
 z=pd.DataFrame(out,columns=['variante','dominio','senal','ajuste','n','gl','r','li','ls','beta','p','p_perm','p_hc3','min','max'])
 z['q']=bh(z.p_perm)
 save(z,'fragilidad')
 print(z[(z.senal=='fraccion')|(z.variante=='alternativa')].drop(columns=['ajuste','li','ls','gl','p','beta']).round(4).to_string(index=False))
if __name__=='__main__':main()
