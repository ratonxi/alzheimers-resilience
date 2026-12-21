"""Reproducir predicciones agregadas de un proyecto local de confianza. No importar pesos ajenos."""
from r7_bomba_fenotipos import *
import hashlib,json,os
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from rdkit.Chem import Descriptors
from functools import lru_cache
SOURCE={'score_local.py':'5b8d7998a71bdd010722e5aa3bde623468392bc56fc73c7ecfb8ea7c261f98c2','prepare_datasets.py':'f74dfcb96de0a74c2348bf9519eef6482f4a8c0da2a694773335e287368c83ba','train_local_gbdt_mpnn.py':'d98136954fcb7d437206d669942c6af82d5c86fedc1f633c3651d7e9c3fbe746'}
def check(lab,out):
 script=lab/'src/bbb';mc=lab/'models/bbb_local'
 listing=[]
 for f,sha in SOURCE.items():assert hashlib.sha256((script/f).read_bytes()).hexdigest()==sha
 for name in ['pgp_broccatelli','kpuu_brain','bbb_combined_cls','b3db_logbb']:
  for k in range(5):
   for f in ['preproc.pkl','xgb.json','mpnn.pt','resmlp.pt','lgbm.joblib']:
    p=mc/name/('fold_'+str(k))/f
    listing.append(dict(archivo=p.relative_to(mc).as_posix(),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
 tab=pd.DataFrame(listing)
 target=out/'r7_bomba_huellas.tsv'
 if target.exists():assert tab.equals(pd.read_csv(target,sep='\t'))
 else:tab.to_csv(target,sep='\t',index=False)
 sys.path.insert(0,str(script))
 import torch
 torch.set_num_threads(2);torch.set_num_interop_threads(1)
 import score_local as sc
 assert Path(sc.__file__).resolve()==(script/'score_local.py').resolve()
 return sc,mc
def census(src):
 data=[]
 for tid,name in [('CHEMBL1804','SSTR2'),('CHEMBL1853','SSTR4')]:
  rows=[]
  for p in sorted(src.glob('R7_actividad_'+tid+'_*.json'),key=lambda p:int(p.stem.split('_')[-1])):
   w=json.loads(p.read_bytes());rows.extend(w['activities'])
  x=pd.DataFrame(rows)
  x['peso']=x.canonical_smiles.map(lambda s:Descriptors.MolWt(Chem.MolFromSmiles(s))if isinstance(s,str)else np.nan)
  x['pag2']=x.index<1000
  x['p']=x.pchembl_value.astype(float)
  a=x[x.peso.le(600)].sort_values('p',ascending=False)
  b=a.drop_duplicates('molecule_chembl_id').copy()
  b['receptor']=name
  for k in ['pag2','ec','f']:
   if k=='ec':a[k]=a.standard_type.eq('EC50')
   if k=='f':a[k]=a.assay_type.eq('F')
   b[k]=b.molecule_chembl_id.isin(a.loc[a[k],'molecule_chembl_id'])
  b['smiles']=b.canonical_smiles
  data.append(b[['receptor','smiles','pag2','ec','f']])
 return pd.concat(data,ignore_index=True)
@lru_cache(maxsize=None)
def info(s):
 m=Chem.MolFromSmiles(s)
 if not m:return None,None
 return inchi.MolToInchiKey(m).split('-')[0],MurckoScaffoldSmiles(mol=m,includeChirality=False)
def run(src,lab,out):
 sc,mc=check(lab,out);print('Modelos',flush=True)
 samples=pd.read_parquet(lab/'results/bbb_r7/r7_dcv_sstr_rph3a_candidates.parquet')
 ctrl=samples[samples.pred_p_pgp_efflux.notna()].reset_index(drop=True)
 assert len(ctrl)==21
 chem=census(src);print('Censo',len(chem),flush=True)
 test=pd.read_excel(src/SRC,sheet_name='Table S2',header=2,engine='calamine')
 test=test[test[S].notna()].reset_index(drop=True)
 test=test.rename(columns={'SMILES':'smiles'})
 all_s=pd.concat([ctrl.smiles,chem.smiles,test.smiles],ignore_index=True)
 inputs=pd.DataFrame(dict(s=all_s.unique()))
 raw=sc.score_dataframe_local(inputs,'s',mc).set_index('s')
 print('Puntuaciones',len(raw),flush=True)
 m=raw.loc[ctrl.smiles].reset_index()
 val=[]
 for k in ['pred_p_pgp_efflux','pred_kpuu','pred_p_bbb','cns_mpo']:
  err=np.abs(m[k].values-ctrl[k].values)
  val.append(dict(medida=k,n=len(ctrl),max_error=err.max(),media_error=err.mean()))
 print(val,flush=True)
 pd.DataFrame(val).to_csv(out/'r7_bomba_control.tsv',sep='\t',index=False)
 assert val[0]['max_error']<.002 and val[1]['max_error']<.002
 from rdkit import RDConfig
 from rdkit.Chem import FilterCatalog
 sys.path.append(os.path.join(RDConfig.RDContribDir,'SA_Score'))
 import sascorer
 def cat(which):
  par=FilterCatalog.FilterCatalogParams();par.AddCatalog(which)
  return FilterCatalog.FilterCatalog(par)
 bp=cat(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
 pp=cat(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
 def rule(s):
  mol=Chem.MolFromSmiles(s)
  return round(float(sascorer.calculateScore(mol)),3)<=4 and not bp.HasMatch(mol)and not pp.HasMatch(mol)
 valid=raw.loc[pd.Index(pd.concat([ctrl.smiles,chem.smiles]).unique())]
 raw['resto']=valid.bbb_clean_smiles.apply(rule)
 hm=raw.loc[ctrl.smiles]
 passed=hm.pred_p_bbb.ge(.55)&hm.pred_kpuu.ge(.25)&hm.cns_mpo.ge(4.)&hm.resto
 assert np.array_equal((passed&hm.pred_p_pgp_efflux.le(.50)).values,ctrl.passes_bbb_medchem_gate.values)
 pd.DataFrame([dict(n=len(hm),pasan=ctrl.passes_bbb_medchem_gate.sum(),sin_columna=passed.sum())]).to_csv(out/'r7_bomba_r7.tsv',sep='\t',index=False)
 d=chem.join(raw,on='smiles');rows=[]
 for lab1,a in d.groupby('receptor'):
  for count,z in [('dos_paginas',a[a.pag2]),('completo',a)]:
   for filt,x in [('todos',z),('EC50',z[z.ec]),('funcionales',z[z.f])]:
    score=x.pred_p_pgp_efflux
    sel=x.pred_p_bbb.ge(.55)&x.pred_kpuu.ge(.25)&score.le(.50)&x.cns_mpo.ge(4.)
    rows.append(dict(receptor=lab1,fuente=count,subgrupo=filt,n=len(x),ge080=score.ge(.8).sum(),le050=score.le(.5).sum(),le060=score.le(.6).sum(),p_min=score.min(),p_mediana=score.median(),kp_max=x.pred_kpuu.max(),kp25=x.pred_kpuu.ge(.25).sum(),usando_umbral_parcial=sel.sum(),usando_umbral_total=(sel&x.resto).sum(),sin_columna=(x.pred_p_bbb.ge(.55)&x.pred_kpuu.ge(.25)&x.cns_mpo.ge(4.)&x.resto).sum()))
 frame=pd.DataFrame(rows);frame.to_csv(out/'r7_bomba_chembl.tsv',sep='\t',index=False)
 print(frame[frame.subgrupo=='todos'].to_string(index=False),flush=True)
 y=test.join(raw,on='smiles')
 train=lab/'data/bbb/processed'
 mat={}
 for f in ['pgp_broccatelli','bbb_combined_cls','kpuu_brain','b3db_logbb']:
  inp=pd.read_parquet(train/(f+'.parquet'))
  who=[info(sc.clean_drug_smiles(s)[0])for s in inp.canonical_smiles]
  mat[f]=({a for a,b in who},{b for a,b in who})
 y[['tipo','base']]=pd.DataFrame([info(s)for s in y.bbb_clean_smiles],index=y.index)
 assert y.tipo.notna().all()
 all_chem=set.union(*[w[0]for w in mat.values()])
 mol,core=mat['pgp_broccatelli'];subsets=[]
 for label,p in [('toda_tabla',y),('externa',y[~y.tipo.isin(mol)]),('otras_bases',y[~y.base.isin(core)&y.base.ne('')]),('otras_tareas',y[~y.tipo.isin(all_chem)])]:
  status=p.groupby('tipo')[S].agg(['min','max'])
  ok=status.index[status['min'].eq(status['max'])]
  v=p[p.tipo.isin(ok)].groupby('tipo')[[S,'pred_p_pgp_efflux']].mean()
  describe(v[S],v.pred_p_pgp_efflux,dict(panel=label,filas=len(p),repetidas_o_dispares=len(p)-len(v)),subsets)
 z=pd.DataFrame(subsets);z.to_csv(out/'r7_bomba_transporte.tsv',sep='\t',index=False)
 print(z[z.umbral_ge==.8].round(4).to_string(index=False))
if __name__=='__main__':run(Path('fuentes'),Path(sys.argv[1]),Path('res'))
