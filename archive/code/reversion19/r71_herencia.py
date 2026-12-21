"""Relaciona candidatos históricos y valores brutos de FG-Kpuu, en lectura.
La identidad de una cifra y una clave no verifica por sí sola el origen documental.
"""
from pathlib import Path
import numpy as np,pandas as pd,sys
from rdkit import RDLogger
from r71_transporte import prepare
from r71_indice import put
from r71_archivo import pr
from verificar_watanabe import load,workbook,matched,ASSAY,check
def audit(path,lab,src,out):
 RDLogger.DisableLog('rdApp.*')
 k=pr(path,'kp_completo')
 e=k.loc[k.standard_type.eq('K(p,uu,brain)')].copy()
 xlsx,desc,acts,record=load(src)
 w=workbook(xlsx)
 c=pd.DataFrame(check(w,record,acts))
 act=c.loc[c.assay==ASSAY]
 u=e[e.ensayo.eq(ASSAY)]
 assert len(u)==28 and np.array_equal(np.sort(u.activity_id),np.sort(act.activity))
 for a in acts[ASSAY]:
  p=u[u.activity_id==a['activity_id']].iloc[0]
  assert p.description==desc[ASSAY] and p.standard_value==float(a['standard_value']) and p.chembl_id==a['molecule_chembl_id']
  assert p.record_id==a['record_id']
 lp=lab/'data/bbb'
 y=prepare(pd.read_parquet(lp/'processed/kpuu_brain.parquet'),'canonical_smiles',True)
 x=prepare(pd.read_csv(lp/'kpuu_fgkpuu_extracted.csv'),'smiles_raw',True)
 assert len(y)==460 and len(x)==509
 x['orden']=np.arange(len(x))
 x['pertenece']=x.source_split.str.contains('ChEMBL2023')
 b=pr(path,'segun_clave');t=b[b.ronda.gt(1)&b.revisar_por_cambio].copy()
 e=prepare(e,'canonical_smiles',True)
 d=e.merge(x[['orden','clave','padre','source_split','kpuu','pertenece']],on='padre',suffixes=['','_x'])
 d=d[np.isclose(d.standard_value,d.kpuu,rtol=0.,atol=1.e-7)&d.standard_relation.eq('=')&d.standard_units.isna()].copy()
 d['misma_clave']=d.standard_inchi_key.eq(d.clave_x)
 d['etiqueta_KO']=d.description.str.contains(r'deficient|knock[- ]?out',case=False,na=False)
 d['otra_condicion']=d.etiqueta_KO&~d.ensayo.eq(ASSAY)
 d['matriz']=np.select([d.description.str.contains('plasma',case=False),d.description.str.contains('blood',case=False)],['plasma','sangre'],default='otra')
 du=d[d.ensayo.eq(ASSAY)].merge(act,left_on='activity_id',right_on='activity',validate='1:1')
 assert len(du)==28 and du.pertenece.all()and du.misma_clave.sum()==27 and du.orden.is_unique
 du['en_entrenamiento']=du.padre.isin(y.padre)
 du['en_cambio']=du.clave_x.isin(t.clave)
 du['en_r34']=du.clave_x.isin(t.loc[t.ronda.isin([3,4]),'clave'])
 du['WT']=du.worksheet_row.map({v['row']:v['Q']for v in w.values()})
 du['KO']=du.worksheet_row.map({v['row']:v['U']for v in w.values()})
 assert (np.abs(du.kpuu-du.WT)<=.000500001).all()and(np.abs(du.kpuu-du.KO)>.0005).all()
 du['aparece_otra_medida']=du.padre.map(x.groupby('padre').size()).gt(1)
 d1=du[['chembl_id','activity_id','mapping','misma_clave','en_entrenamiento','en_cambio','en_r34','aparece_otra_medida','crosses_025','source_split']].sort_values('chembl_id')
 d1.to_csv(out/'r71_wat_solapamiento.tsv',sep='\t',index=False)
 print(d1.drop(columns=['chembl_id','activity_id','mapping','source_split']).sum(),flush=True)
 counts=[]
 for mode,a in [('por_padre',d),('clave_completa',d[d.misma_clave])]:
  for key,h in x.groupby('source_split'):
   t1=a[a.source_split==key];ii=t1.groupby('orden').size()
   counts.append(dict(tipo=mode,fuente=key,n=len(h),halladas=t1.orden.nunique(),inequivocas=ii.eq(1).sum(),varias=ii.gt(1).sum(),
      coincide_otra_condicion_KO=t1.loc[t1.otra_condicion,'orden'].nunique(),etiqueta_por_revisar=t1.loc[t1.ensayo.eq(ASSAY),'orden'].nunique(),
      matriz_sangre=t1.loc[t1.matriz.eq('sangre'),'orden'].nunique(),rata=t1.loc[t1.assay_organism.eq('Rattus norvegicus'),'orden'].nunique()))
 pd.DataFrame(counts).to_csv(out/'r71_wat_origen.tsv',sep='\t',index=False)
 pairs=d.loc[d.pubmed_id.eq(22112383)&d.assay_organism.eq('Rattus norvegicus')&d.misma_clave]
 assert len(pairs)==6 and pairs.chembl_id.nunique()==3 and pairs.orden.nunique()==6
 rows=[]
 for code,h in pairs.groupby('chembl_id'):
  h=h.sort_values('etiqueta_KO');f,g=h.kpuu.tolist()
  assert h.etiqueta_KO.tolist()==[False,True]
  w0=h.clave_x.iloc[0];rr=y[y.clave.eq(w0)]
  assert len(rr)==1 and len(x[x.clave.eq(w0)])==2
  val=rr.iloc[0].kpuu
  assert abs(val-np.sqrt(f*g))<1.e-9
  m0=t[t.clave.eq(w0)]
  alt=d[d.orden.isin(h.orden)&~d.activity_id.isin(h.activity_id)]
  rows.append(dict(compuesto=code,nombre=h.pref_name.iloc[0],actividad_control=h.activity_id.iloc[0],actividad_deficiencia=h.activity_id.iloc[1],
   control=f,deficiencia=g,geometrica=val,cambio_025=(f<.25)!=(val<.25),
   otras_coincidencias=len(alt),filas_rescatadas=len(m0),r2_con_filtro_geriatrico=m0.filtro_geriatrico_anterior.eq('SI').sum()))
 print(pd.DataFrame(rows).to_string(index=False),flush=True)
 pd.DataFrame(rows).to_csv(out/'r71_wat_mezclas.tsv',sep='\t',index=False)
 put(d[['activity_id','molregno','chembl_id','assay_id','pubmed_id','source_split','orden','assay_organism','misma_clave','matriz','etiqueta_KO','otra_condicion']],path/'origenes_coincidentes.parquet')
if __name__=='__main__':audit(*map(Path,sys.argv[1:]))
