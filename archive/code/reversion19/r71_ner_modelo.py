from r71_ensayo_modelo import check,Path,pd,np,sys,RDLogger,prepare,put
import hashlib
SRC='R71_jm0c02011_si_002.xlsx'
def source0(src):
 path=src/SRC
 assert hashlib.sha256(path.read_bytes()).hexdigest()=='14a3d297c4a3b5bdf18f8c500183cad02eedba14f6df05758f2bd10c935cea0e'
 x=pd.read_excel(path,sheet_name=[0,1,6],header=None,engine='calamine')
 a,b,h=list(x.values())
 assert a.shape==(398,7)and b.shape==(51,7)and h.shape==(52,30)
 return a,b,h
def calc(lab,path,out,src):
 RDLogger.DisableLog('rdApp.*')
 a,b,h=source0(src)
 f=out/'r7_bomba_huellas.tsv'
 assert f.exists()and len(pd.read_csv(f,sep='\t'))==100
 sc,mc=check(lab,out)
 print('Referencias de modelos verificadas',flush=True)
 samples=pd.read_parquet(lab/'results/bbb_r7/r7_dcv_sstr_rph3a_candidates.parquet')
 ctrl=samples[samples.pred_p_pgp_efflux.notna()].reset_index(drop=True)
 entries=pd.concat([a.iloc[1:,1],b.iloc[1:,1],h.iloc[2:,4]],ignore_index=True)
 assert not entries.isna().any()
 d=pd.DataFrame({'s':pd.concat([ctrl.smiles,entries],ignore_index=True).unique()})
 a=sc.score_dataframe_local(d,'s',mc)
 assert a.s.equals(d.s)
 q=a.set_index('s').loc[ctrl.smiles].reset_index()
 for name in ['pred_p_pgp_efflux','pred_kpuu','pred_p_bbb','cns_mpo']:
  err=np.abs(q[name].to_numpy()-ctrl[name].to_numpy())
  print(name,len(err),err.max(),flush=True)
  assert err.max()<.002
 y=a[a.s.isin(set(entries))].rename(columns={'pred_p_pgp_efflux':'pred_p_pgp_inhibition'})
 y=prepare(y,'s',parents=True)
 y['normalizada']=prepare(y,'bbb_clean_smiles').clave
 put(y[['s','clave','base','padre','normalizada','bbb_domain_flag','pred_kpuu','pred_p_pgp_inhibition','cns_mpo','pred_p_bbb']],path/'ner_pronostico.parquet')
if __name__=='__main__':calc(*map(Path,sys.argv[1:]))
