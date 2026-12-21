"""Cotejo local de Kp,uu. Requiere la versión de confianza ya contrastada del programa original."""
from pathlib import Path
import sys
import pandas as pd,numpy as np
from r7_bomba_modelo import check
from r71_transporte import prepare
from rdkit import RDLogger
from r71_indice import put
def calc(lab,path,out):
 RDLogger.DisableLog('rdApp.*')
 f=out/'r7_bomba_huellas.tsv'
 assert f.exists()and len(pd.read_csv(f,sep='\t'))==100
 sc,mc=check(lab,out)
 print('Comprobadas 100 huellas del modelo local.',flush=True)
 samples=pd.read_parquet(lab/'results/bbb_r7/r7_dcv_sstr_rph3a_candidates.parquet')
 ctrl=samples[samples.pred_p_pgp_efflux.notna()].reset_index(drop=True)
 k=pd.read_parquet(path/'kp_smiles.parquet')
 x=prepare(k,'canonical_smiles')
 z=x.clave.ne(x.standard_inchi_key)|x.clave.isna()
 print('Clave RDKit distinta',z.sum(),'de',len(x),flush=True)
 assert len(ctrl)==21 and len(x)==922
 d=pd.DataFrame({'s':pd.concat([ctrl.smiles,x.canonical_smiles],ignore_index=True).unique()})
 a=sc.score_dataframe_local(d,'s',mc)
 assert a.s.equals(d.s)
 q=a.set_index('s').loc[ctrl.smiles].reset_index()
 for name in ['pred_p_pgp_efflux','pred_kpuu','pred_p_bbb','cns_mpo']:
  err=np.abs(q[name].to_numpy()-ctrl[name].to_numpy())
  print(name,len(err),err.max(),flush=True)
  assert err.max()<.002
 y=x.merge(a.rename(columns={'pred_p_pgp_efflux':'pred_p_pgp_inhibition'}),left_on='canonical_smiles',right_on='s',validate='m:1')
 assert len(y)==len(x)
 y['normalizada']=prepare(y,'bbb_clean_smiles').clave
 y['error_clave']=z.to_numpy()
 put(y[['chembl_id','molregno','standard_inchi_key','clave','normalizada','error_clave','bbb_domain_flag','pred_kpuu','pred_p_pgp_inhibition','cns_mpo','pred_p_bbb']],path/'kp_pronostico.parquet')
if __name__=='__main__':calc(*map(Path,sys.argv[1:]))
