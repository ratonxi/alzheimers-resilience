"""Ejecutar en un directorio de resultados nuevo. Nunca reescribe los programas y resultados de las rondas previas."""
from pathlib import Path
import tempfile,hashlib,sys,argparse,shutil
import numpy as np,pandas as pd
import r71_nucleo as core
from r71_transporte import source,prepare,match,in_panel,corrected_gate,FILES,L,N,digest,require,score
from auditar_elmkvist import table,amounts
from auditar_auc_r7 import run as legacy_auc,SOURCE
from r71_lectura_red import complete,pair_stats,counts,windows,arms,replay
from rdkit import RDLogger
HERE=Path(__file__).parent.resolve()
FNAME='pr5c01160_si_002.zip'
FSHA='073ed1ee51471600ccbd4c35ba2c89a491e198d9b8770b5f66f57c0a0a5eaa01'
def tsv(t,p):
 t.to_csv(p,sep='\t',index=False)
def proteinas(src,out):
 p=src/FNAME
 require(digest(p)==FSHA,'No se reconoce la versión de las tablas de Elmkvist')
 rows=[]
 for k in [2,3,5,6]:
  q=table(p,k)
  y,m=amounts(q,k)
  rows.append(core.elmkvist('S'+str(k),q.iloc[:,0],y.to_numpy(),m))
 a=pd.concat(rows,ignore_index=True)
 tsv(a,out/'fracciones_71.tsv')
 v=a[a.tabla.isin(['S5','S6'])].copy()
 for g,r,expected in [('VGF','SCG23',[-34.8,-34.8]),('RPH3A','SSV5',[-26.2,-29.5]),('SCG23','SSV5',[1.5,-2.5])]:
  y=v.loc[v.analito.eq(g)&v.referencia.eq(r),'porcentaje'].to_numpy()
  require(np.allclose(y,expected,rtol=0.,atol=.051),f'Cotejo de {g} respecto a {r}: {y}')
 print('Fracciones',len(a),flush=True)
def redes(lab,out,red):
 src=lab/'results/circuit_r7'/SOURCE
 a,b=legacy_auc(src)
 require(a.aciertos.sum()==1536 and a.empates.sum()==23696 and (a.rotos_favor+a.rotos_contra).sum()==16043,'Tabla original')
 tsv(a,out/'auc_71.tsv')
 if red is not None:
  d=complete(red,14)
  v=replay(d,src)
  require((v.resto==0).all(),'Cotejo de las variables de la red')
  tsv(v,out/'reproduccion_por_ventana.tsv')
  z=[]
  for g in arms:
   for win in windows:
    t=d[(80000,g)]
    x,y=[counts(t[(t.ventana==win)&t.prueba.eq(k)].sort_values('red'))[1]for k in ['pista','senuelo']]
    h=core.exact(x,y)
    base=a[(a.ventana==win)&a.grupo.eq(g)].iloc[0]
    require(h['auc']==base.AUC_fraccion and h['aciertos']==64 and h['empates_entre_pistas']==base.empates,'Lectura por ventana')
    z.append(dict(grupo=g,ventana=win,**h))
  tsv(pd.DataFrame(z),out/'contadores_71.tsv')
 print('AUC y empates',len(a),flush=True)
def barrera(lab,src,out):
 RDLogger.DisableLog('rdApp.*')
 x,rat=source(src)
 hashes=pd.read_csv(HERE/'res/r71_proveniencia.tsv',sep='\t').set_index('ronda')
 inputs=[];results=[];stats=[]
 for i,base in zip([1,2,3,4,5,7],[*FILES,'bbb_r7/r7_dcv_sstr_rph3a_candidates']):
  path=lab/'results'/(base+'.parquet')
  sha=digest(path)
  require(sha==hashes.at[i,'sha256'],'Tabla de origen diferente. Revise las reglas para R'+str(i))
  d=pd.read_parquet(path)
  if i==7:d=d[d.section_type.eq('CANDIDATE_PHARMACOLOGY_GATE')].copy()
  old,new=in_panel(d,i)
  rev=new.copy()
  if i==2:rev=corrected_gate(d.assign(verified_human_csf_kpuu_override=False),2)
  if i==5:
   valid=d.bbb_clean_smiles.notna()&d.bbb_mw_clean.le(900.)&d.bbb_clean_smiles.ne('[Li+]')
   d=d.assign(bbb_domain_flag=np.where(valid,'small_molecule_in_domain','UNKNOWN'))
  y=core.bbb(d)
  check=core.bbb(d.assign(**{L:1.-d[L]}))
  require(y.drop(columns=N).equals(check.drop(columns=N)),'Veto activo en R'+str(i))
  require(L not in y and 'bbb_composite_score'not in y and N in y,'Alias antiguo')
  delta=(y.bbb_indice_recalculado-score(d)).abs()
  require(delta[new].max()<1.e-6,'Error de índice')
  y['ronda']=i;y['fila']=d.index;y['sha256_origen']=sha
  y['id_chembl']=d['chembl_id' if i<=2 else 'molecule_chembl_id']
  y['decision_previa']=old
  y['sin_veto_aislado']=new
  y['cumple_otros_criterios_sin_excepciones']=rev
  y['revisar_por_cambio']=new&~old
  y['filtro_geriatrico_anterior']=d['is_geriatrically_viable'+('_r2'if i==2 else '')].map({True:'SI',False:'NO'})if i<=2 else 'UNKNOWN'
  y['advertencia_destacada_anterior']=d.black_box_warning.map({True:'SI',False:'NO'})if i<=2 else 'UNKNOWN'
  y['virtual']=d.synthesis_evidence_status.eq('VIRTUAL_UNSYNTHESIZED_DESIGN')if i==7 else d.record_role.eq('XMU_BIOISOSTERE')if i==5 else False
  y['estado_revision']=np.where(y.virtual,'APARTAR_VIRTUAL',np.where(y.filtro_geriatrico_anterior.eq('NO'),'ALERTA_PREVIA',np.where(rev,'EVALUAR_EVIDENCIA','OTRAS_RESTRICCIONES')))
  y['riesgo_clinico']='SIN_VERIFICAR'
  y['autorizacion_clinica']='NO_EVALUADA'
  inputs.extend(d[{5:'bbb_clean_smiles',7:'smiles'}.get(i,'canonical_smiles')].tolist())
  results.append(y)
  stats.append(dict(ronda=i,n=len(d),previo=old.sum(),sin_veto=new.sum(),sin_excepciones=rev.sum(),cambio=(new&~old).sum(),
             no_evaluar_virtual=y.virtual.sum(),diferencia_max=delta[new].max(),filas_que_cambian_al_invertir_inhibicion=0))
  print('Ronda',i,len(y),flush=True)
 y=pd.concat(results,ignore_index=True)
 # La columna de estructura es transitoria. Solo se exporta la clave de cruce.
 u=prepare(pd.DataFrame(dict(SMILES=inputs)),parents=True)
 u=match(u,x,rat)
 for c in [*core.LABS,*['fuente_'+c for c in core.LABS],'clave','base','padre','revisar_transporte','transporte_S2','solo_bibliografia','kp_rata_min','kp_rata_max']:
  y[c]=u[c]
 y['origen_etiquetas']='10.1021/acs.molpharmaceut.5c01065.s002'
 y['dominio_aproximado_R5']=y.ronda.eq(5)
 y['estructura_sin_clave']=y.clave.isna()
 check=core.bbb(y)
 require(check[core.LABS].equals(y[core.LABS]),'Etiquetas de evidencia')
 require(y[y.virtual].estado_revision.eq('APARTAR_VIRTUAL').all(),'No aparta el diseño virtual')
 t=y[y.ronda.isin([3,4])&y.revisar_por_cambio]
 require(len(t)==263 and t.clave.nunique()==259 and t.base.nunique()==249,'Detección de duplicados')
 require(y.loc[y.ronda.eq(2)&y.filtro_geriatrico_anterior.eq('SI'),'cumple_otros_criterios_sin_excepciones'].sum()==241,'Excepciones sin apoyo')
 require(not y.duplicated(['ronda','fila']).any(),'La tabla de origen no es unívoca')
 y.to_parquet(out/'estado_evidencia_71.parquet',index=False)
 tsv(pd.DataFrame(stats),out/'barrera_71.tsv')
 print('Registros de evidencia',len(y),flush=True)
def run(lab,src,out,red=None):
 require(sys.flags.optimize==0,'No usar Python -O')
 lab=lab.resolve();src=src.resolve();out=out.resolve()
 require(not out.exists(),'La salida debe ser una carpeta nueva')
 for folder in [lab/'results',lab/'models',lab/'src',lab/'audit',lab/'data/bbb',src]:
  require(not out.is_relative_to(folder.resolve()),'Usar un destino independiente')
 out.parent.mkdir(exist_ok=True,parents=True)
 with tempfile.TemporaryDirectory(dir=out.parent,prefix='r71_')as tp:
  stage=Path(tp)/'instancia';stage.mkdir()
  proteinas(src,stage);redes(lab,stage,red);barrera(lab,src,stage)
  tsv(pd.DataFrame([dict(archivo=p.name,sha256=digest(p),bytes=p.stat().st_size)for p in sorted(stage.glob('*'))]),stage/'huellas.tsv')
  require(not out.exists(),'La ruta de salida apareció durante el proceso')
  stage.rename(out)
 print('OK',out,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for k in ['laboratorio','fuentes','salida']:p.add_argument('--'+k,type=Path,required=True)
 p.add_argument('--red',type=Path)
 a=p.parse_args()
 run(a.laboratorio,a.fuentes,a.salida,a.red)
