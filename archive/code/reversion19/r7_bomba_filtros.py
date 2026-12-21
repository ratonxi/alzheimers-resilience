"""Prueba de dependencia de la columna pgp. Solo recuentos, sin cambiar el proyecto de origen."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib
from sklearn.metrics import roc_auc_score
FILES=['bbb/approved_drugs_bbb_scored','bbb/approved_drugs_bbb_scored_r2','bbb/resilience_target_all_ligands_scored','bbb/r4_lipid_mito_all_ligands_scored','wetlab/compound_panel_and_lats_leads']
FLAGS=['is_cns_penetrant','is_cns_penetrant_r2','is_clean_cns_lead','is_clean_cns_lead_r4','passes_r5_cns_medchem_gate']
def mask(d,round):
 m=d.bbb_domain_flag.eq('small_molecule_in_domain')if round!=5 else (d.bbb_clean_smiles.notna()&d.bbb_mw_clean.le(900.)&d.bbb_clean_smiles.ne('[Li+]'))
 b,k,o=d.pred_p_bbb,d.pred_kpuu,d.cns_mpo
 limit=[.5,.6,.5,.55,.5][round-1]
 lab=d.pred_p_pgp_efflux.le(limit)
 rest=np.zeros(len(d),bool)
 if round==1:
  rest=m&b.ge(.6)&k.ge(.20)&o.ge(3.2)
  u=m&k.ge(.35)&d.pred_logbb.ge(0)&o.ge(3.5)
 elif round==2:u=m&((b.ge(.5)&k.ge(.20))|d.verified_human_csf_kpuu_override)&o.ge(3.)
 elif round==3:u=m&b.ge(.60)&k.ge(.25)&o.ge(3.5)&d.pains_alerts.eq(0)&d.best_potency_nm.le(100.)
 elif round in [4,5]:u=m&b.ge(.50 if round==4 else .55)&k.ge(.25)&o.ge(3.5 if round==4 else 4.)&d.pains_alerts.eq(0)&d.brenk_alerts.eq(0)&d.sa_score.le(4)
 else:raise ValueError()
 return rest|(u&lab),rest|u,limit
def summarize(root,out):
 z=[]
 def base(p):return dict(archivo=str(p.relative_to(root)).replace('\\','/'),sha256=hashlib.sha256(p.read_bytes()).hexdigest())
 for i,key in enumerate(FILES,1):
  p=root/'results'/(key+'.parquet');d=pd.read_parquet(p)
  a,b,lim=mask(d,i);valid=d[FLAGS[i-1]].notna()
  for control in [False,True]if i<=2 else [False]:
   v=d['is_geriatrically_viable'+('_r2'if i==2 else '')]if control else pd.Series(True,index=d.index)
   n=d[('is_cns_viable'+('_r2'if i==2 else ''))if control else FLAGS[i-1]]
   original=valid&a&v
   revised=valid&b&v
   assert not (original&~revised).any()
   mismatch=((n.fillna(False).astype(bool)!=original)&valid).sum()
   z.append(dict(**base(p),ronda=i,geriatria=control,umbral=lim,filas=len(d),validas=valid.sum(),equipo=n.sum(),reproducido=original.sum(),discrepancias=mismatch,sin_columna=revised.sum(),cambio=(revised&~original).sum(),sin_dato=(revised&~original&d.pred_p_pgp_efflux.isna()).sum(),unicos_afectados=d.loc[revised&~original,'molecule_chembl_id'].nunique()if 'molecule_chembl_id'in d else np.nan))
 p=root/'results/bbb/oof_pgp_broccatelli.parquet'
 o=pd.read_parquet(p)
 train=pd.read_parquet(root/'data/bbb/processed/pgp_broccatelli.parquet')
 joint=train.merge(o,on=['canonical_smiles','scaffold_fold','y'],validate='one_to_one')
 assert len(joint)==len(train)==len(o)
 info=[]
 for tag,w in [('total',o)]+[('pliegue_'+str(i),v)for i,v in o.groupby('scaffold_fold')]:
  info.append(dict(**base(p),grupo=tag,n=len(w),y1=w.y.sum(),y0=(w.y==0).sum(),auc_inhibidor=roc_auc_score(w.y,w.pred_ensemble)))
 for file,rows in [('filtros',z),('pliegues',info)]:pd.DataFrame(rows).to_csv(out/('r7_bomba_'+file+'.tsv'),sep='\t',index=False)
 print(pd.DataFrame(z).drop(columns=['archivo','sha256']).to_string(index=False))
 print(info[0]['auc_inhibidor'])
 assert all(t['discrepancias']==0 for t in z)
if __name__=='__main__':
 import sys
 summarize(Path(sys.argv[1]),Path(sys.argv[2]))
