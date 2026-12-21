"""Lectura inmutable de R1–5 y R7. Comprueba los filtros y construye una versión de investigación.
Sin recomendación de uso y sin confundir una etiqueta agregada, predicción y transporte medido."""
from pathlib import Path
import numpy as np,pandas as pd,sys,hashlib,itertools
from rdkit import RDLogger
from r7_bomba_fenotipos import key,SRC
from r7_bomba_filtros import FILES,FLAGS,mask
ABC={'Pgp_substrate':'ABCB1_sustrato','BCRP_substrate':'ABCG2_sustrato','Pgp_inhibitor':'ABCB1_inhibe','BCRP_inhibitor':'ABCG2_inhibe'}
L='pred_p_pgp_efflux'
N='pred_p_pgp_inhibition'
SH='06ae53b432186a89dfd4c5a0be34f23de101780380a1a24f8023040c77cc2b03'
SUB=['ABCB1_sustrato','ABCG2_sustrato']
def digest(p):
 return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def require(ok,desc):
 if not ok: raise ValueError(desc)
def prepare(x,col='SMILES',parents=False):
 d=x.copy()
 d['clave']=d[col].map(lambda v:key(v,'completa')if isinstance(v,str)and v else None)
 d['base']=d.clave.str.split('-').str[0]
 if parents:d['padre']=d[col].map(lambda v:key(v,'padre')if isinstance(v,str)and v else None)
 return d
def source(src,parents=True):
 p=src/SRC
 require(digest(p)==SH,'Ha cambiado el suplemento de los transportadores')
 a=pd.read_excel(p,sheet_name=['Table S1','Table S2','Table S5'],header=2,engine='calamine')
 z=[]
 for sheet,n in zip(['S1','S2'],[513,8794]):
  x=a['Table '+sheet]
  require(len(x)==n and set(x[list(ABC)].stack().dropna().unique())<={0.,1.},'Clases de S1/S2')
  m=x[['SMILES',*ABC]].copy()
  m['fuente']=x.Source if sheet=='S2'else 'DrugBank'
  m['hoja']=sheet
  z.append(m)
 lab=prepare(pd.concat(z,ignore_index=True),parents=parents)
 rat=prepare(a['Table S5'][['SMILES','Kp,uu,brain']].rename(columns={'Kp,uu,brain':'kp_rata'}))
 require(len(rat)==85 and rat.kp_rata.gt(0).all(),'Kp,uu S5')
 return lab,rat
def collapse(lab,k='clave'):
 rows=[]
 for col,name in ABC.items():
  y=lab.dropna(subset=[k,col]).copy()
  w=y.groupby(k)[col]
  score=w.first().map({1.:'POSITIVO',0.:'NEGATIVO'}).mask(w.nunique().gt(1),'CONFLICTO')
  src=(y.hoja+'/'+y.fuente).groupby(y[k]).agg(lambda v:'|'.join(sorted(set(v))))
  rows.extend([score.rename(name),src.rename('fuente_'+name)])
 return pd.concat(rows,axis=1)
def match(d,lab,rat):
 y=d.copy()
 for key_,suf in [('clave',''),('padre','_otra_sal'),('base','_conectividad')]:
  c=collapse(lab,key_)
  y=y.join(c.add_suffix(suf),on=key_,validate='many_to_one')
  for col in c:
   y[col+suf]=y[col+suf].fillna('UNKNOWN')
 for name in ABC.values():
  y[name+'_M']=y[name].mask(~y['fuente_'+name].str.contains('S2/'),'UNKNOWN')
  y[name+'_revisar']=(y[name+'_otra_sal'].ne('UNKNOWN')&y[name+'_otra_sal'].ne(y[name]))|(y[name+'_conectividad'].ne('UNKNOWN')&y[name+'_conectividad'].ne(y[name]))
 y['transporte_clasificado']=y[SUB].ne('UNKNOWN').any(axis=1)
 y['transporte_S2']=y[[c+'_M'for c in SUB]].ne('UNKNOWN').any(axis=1)
 y['solo_bibliografia']=y.transporte_clasificado&~y.transporte_S2
 y['revisar_transporte']=y[[c+'_revisar'for c in SUB]].any(axis=1)
 y['negativos_ambos']=y[SUB].eq('NEGATIVO').all(axis=1)
 y['conflicto']=y[SUB].eq('CONFLICTO').any(axis=1)
 r=rat.dropna(subset=['clave']).groupby('clave').kp_rata
 y=y.join(r.agg(['min','max']).rename(columns={'min':'kp_rata_min','max':'kp_rata_max'}),on='clave',validate='many_to_one')
 y['kp_humano_verificado_aqui']='UNKNOWN'
 return y
def score(d):
 """Solo compara los términos de la regla histórica. Una cifra no es una probabilidad."""
 x=d.pred_log10_kpuu if 'pred_log10_kpuu'in d else np.log10(d.pred_kpuu.where(d.pred_kpuu>0))
 return (.4*d.pred_p_bbb+.35*((x+1.5)/1.5).clip(0,1)+.15*(d.cns_mpo/6).clip(0,1))/.90
def corrected_gate(d,i):
 b,k,o=d.pred_p_bbb,d.pred_kpuu,d.cns_mpo
 valid=d.bbb_domain_flag.eq('small_molecule_in_domain')if i!=5 else (d.bbb_clean_smiles.notna()&d.bbb_mw_clean.le(900.)&d.bbb_clean_smiles.ne('[Li+]'))
 if i==1:return valid&((b.ge(.6)&k.ge(.20)&o.ge(3.2))|(k.ge(.35)&d.pred_logbb.ge(0)&o.ge(3.5)))
 if i==2:return valid&((b.ge(.5)&k.ge(.20))|d.verified_human_csf_kpuu_override)&o.ge(3.)
 if i==3:return valid&b.ge(.60)&k.ge(.25)&o.ge(3.5)&d.pains_alerts.eq(0)&d.best_potency_nm.le(100.)
 require(i in [4,5,7],'Falta una regla de referencia')
 return valid&b.ge(.50 if i==4 else .55)&k.ge(.25)&o.ge(3.5 if i==4 else 4.)&d.pains_alerts.eq(0)&d.brenk_alerts.eq(0)&d.sa_score.le(4)
def in_panel(d,i):
 new=corrected_gate(d,i)
 if i==7:
  yes=d.passes_bbb_medchem_gate.eq(True)
  orig=new&d[L].le(.50)
 else:
  orig,nr,_=mask(d,i)
  yes=d[FLAGS[i-1]].eq(True)
  if i==5:
   valid=d[FLAGS[i-1]].notna()
   orig=orig&valid;nr=nr&valid;new=new&valid
  require(nr.eq(new).all(),'Discrepancia de la regla R'+str(i))
 require(yes.eq(orig).all()and not (orig&~new).any(),'Filtro histórico R'+str(i))
 return yes,new
def panels(lab):
 listed=[];scores=[]
 for i,base in zip([1,2,3,4,5,7],[*FILES,'bbb_r7/r7_dcv_sstr_rph3a_candidates']):
  path=lab/'results'/(base+'.parquet')
  sha=digest(path)
  d=pd.read_parquet(path)
  if i==7:d=d[d.section_type.eq('CANDIDATE_PHARMACOLOGY_GATE')].copy()
  orig,new=in_panel(d,i)
  if i in (1,2):
   viable=d['is_geriatrically_viable'+('_r2'if i==2 else '')].eq(True)
  else:viable=pd.Series(pd.NA,index=d.index,dtype='boolean')
  a=pd.DataFrame(index=d.index)
  a['ronda']=i;a['fila']=d.index;a['sha256']=sha;a['id']=d['chembl_id' if i<=2 else 'molecule_chembl_id']
  a['SMILES']=d[{5:'bbb_clean_smiles',7:'smiles'}.get(i,'canonical_smiles')]
  a['diana']=d.gene_symbol if i in [3,4]else ''
  a['segun_proyecto']=viable
  a['previo']=orig;a['otros_filtros']=new;a['afectada']=new&~orig
  a[N]=d[L];a['pred_kpuu']=d.pred_kpuu
  a['bbb_indice_recalculado']=score(d)
  if i!=5:a['bbb_indice_recalculado']=a.bbb_indice_recalculado.where(d.bbb_domain_flag.eq('small_molecule_in_domain'))
  a['alerta_Brenk']=d.brenk_alerts if 'brenk_alerts' in d else np.nan
  a['etapa']=d.max_phase if 'max_phase'in d else np.nan
  a['riesgo_geriatrico_revisado']=np.where(viable.eq(False).fillna(False),'ALERTA_LOCAL','UNKNOWN')
  a['estado']='REVISION_DE_EVIDENCIA'
  a['estado']=a.estado.mask(~new,'OTRAS_RESTRICCIONES')
  a['accion_anotada']=d.action_inferred if i==3 else ''
  a['potencia_tipo']=d.best_potency_type if 'best_potency_type' in d else ''
  a['evidencia_sintesis']=d.synthesis_evidence_status if i==7 else ''
  err=((a.bbb_indice_recalculado*.90+.10*(1.-d[L].fillna(.5)))-d.bbb_composite_score).abs()
  keep=a.otros_filtros&err.notna()
  if i!=5:require(err[keep].max()<1.e-6,'Error de índice R'+str(i))
  scores.append(dict(ronda=i,sha256=sha,archivo=path.relative_to(lab).as_posix(),filas=len(d),previo=orig.sum(),otros=new.sum(),cambio=a.afectada.sum(),comparables=keep.sum(),error=err[keep].max()))
  require(corrected_gate(d.drop(columns=L),i).eq(corrected_gate(d.assign(**{L:np.nan}),i)).all(),'Invariancia')
  require(score(d.drop(columns=L)).equals(score(d.assign(**{L:0}))), 'Índice depende del dato retirado')
  listed.append(a.reset_index(drop=True))
 tab=pd.concat(listed,ignore_index=True)
 return prepare(tab[tab.otros_filtros].copy(),parents=True),pd.DataFrame(scores)
def stats(a):
 n=len(a)
 v=a.drop_duplicates('clave')
 o=dict(filas=n,no_clave=a.clave.isna().sum(),id=a.id.nunique(),completas=a.clave.nunique(),padres=a.padre.nunique(),conectividades=a.base.nunique(),inhibicion_pgp=v.ABCB1_inhibe.ne('UNKNOWN').sum(),
        con_S2=v.transporte_S2.sum(),solo_S1=v.solo_bibliografia.sum(),conflicto=v.conflicto.sum(),desconocido=(~v.transporte_clasificado).sum(),
        revisar=v.revisar_transporte.sum(),sin_ambos=v.negativos_ambos.sum(),kpuu_rata=v.kp_rata_min.notna().sum(),kpuu_rata_ge025=v.kp_rata_min.ge(.25).sum())
 for p in SUB:
  for c in ['POSITIVO','NEGATIVO','CONFLICTO','UNKNOWN']:o[p+'_'+c]=v[p].eq(c).sum()
 return o
def report(a):
 g=[]
 for i,t in a.groupby('ronda'):
  for condicion,e in [('otros_filtros',t),('previas',t[t.previo]),('cambio',t[t.afectada])]:
   g.append(dict(grupo=str(i),criterio=condicion,**stats(e)))
   if i in [1,2]:
    g.append(dict(grupo=str(i)+'_ger',criterio=condicion,**stats(e[e.segun_proyecto.eq(True)])))
 for label,ids in [('R3R4',[3,4]),('R2R7',[2,3,4,5,7]),('todas',[1,2,3,4,5,7])]:
  d=a[a.ronda.isin(ids)]
  x=d[d.afectada]
  g.append(dict(grupo=label,criterio='cambio',**stats(x)))
  for k in ['clave','base','padre']:
   g.append(dict(grupo=label,criterio='nuevas_'+k,**stats(x[~x[k].isin(d.loc[d.previo,k])])))
 return pd.DataFrame(g)
def run(src,lab,out,local=None):
 RDLogger.DisableLog('rdApp.*')
 inputs,scores=panels(lab);print(scores[['ronda','filas','cambio','error']].to_string(index=False),flush=True)
 x,rat=source(src)
 a=match(inputs,x,rat)
 tab=report(a)
 if local:
  local.mkdir(exist_ok=True,parents=True)
  c=local/'revision_R71.parquet'
  temp=c.with_suffix('.partial')
  a.drop(columns=['SMILES']).to_parquet(temp,index=False)
  temp.replace(c)
 print(tab.query('criterio=="cambio"').to_string(index=False),flush=True)
 for name,q in [('proveniencia',scores),('revision',tab)]:
  q.to_csv(out/('r71_'+name+'.tsv'),sep='\t',index=False)
if __name__=='__main__':
 run(*map(Path,sys.argv[1:]))
