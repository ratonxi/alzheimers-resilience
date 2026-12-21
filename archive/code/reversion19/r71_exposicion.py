"""Comprobación de regresión Kp,uu. Sin extrapolar una exposición humana. Solo agregados."""
from r71_transporte import *
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score,r2_score
from rdkit import Chem,DataStructs
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from functools import lru_cache
gen=GetMorganGenerator(radius=2,fpSize=2048,includeChirality=False)
@lru_cache(maxsize=None)
def bit(s):
 return gen.GetFingerprint(Chem.MolFromSmiles(s))
def nearest(train,test):
 refs=[bit(s)for s in train]
 return np.array([max(DataStructs.BulkTanimotoSimilarity(bit(s),refs))for s in test])
def compare(z,m):
 u=z.log10_kpuu.values
 y=z.pred_ensemble.values
 d=abs(u-y)
 b=dict(grupo=m,n=len(z),mediana_factor=10**np.median(d),p90_factor=10**np.quantile(d,.9),mae=d.mean(),rmse=np.sqrt(np.mean(d**2)),frac2=np.mean(d<=np.log10(2)),rho=spearmanr(u,y).statistic,r2=r2_score(u,y))
 for k in [.20,.25]:
  a=u>=np.log10(k)
  s=y>=np.log10(k)
  yield dict(**b,corte=k,auc=roc_auc_score(a,y)if len(set(a))==2 else np.nan,vp=(a&s).sum(),vn=(~a&~s).sum(),fp=(~a&s).sum(),fn=(a&~s).sum(),positivo=a[s].mean()if s.any()else np.nan,falso_desc =(a&~s).sum()/max(1,(~s).sum()))
def run(src,lab,out,local):
 RDLogger.DisableLog('rdApp.*')
 w=lab/'data/bbb'
 y=pd.read_parquet(w/'processed/kpuu_brain.parquet')
 x=pd.read_csv(w/'kpuu_fgkpuu_extracted.csv')
 from rdkit.Chem.MolStandardize import rdMolStandardize as std
 l,u=std.LargestFragmentChooser(),std.Uncharger()
 x['canonical_smiles']=x.smiles_raw.map(lambda s:Chem.MolToSmiles(u.uncharge(l.choose(Chem.MolFromSmiles(s.strip()))),canonical=True,isomericSmiles=True))
 z=pd.read_parquet(lab/'results/bbb/oof_kpuu_brain.parquet')
 q=z.merge(y,on=['canonical_smiles','murcko_scaffold','scaffold_fold','log10_kpuu'],validate='one_to_one')
 require(len(q)==len(y)==len(z)==460 and q.groupby('murcko_scaffold').scaffold_fold.nunique().max()==1,'pliegues')
 r=x.groupby('canonical_smiles').kpuu
 b=r.agg(['min','max','count','mean'])
 q=q.join(b,on='canonical_smiles')
 require(np.allclose(10**np.log10(x.kpuu).groupby(x.canonical_smiles).mean().loc[q.canonical_smiles],q.kpuu),'Valor agregado')
 q=prepare(q,'canonical_smiles')
 require(q.clave.notna().all(),'InChI de Kp')
 q['cercana']=0.
 for j,u in q.groupby('scaffold_fold'):
  q.loc[u.index,'cercana']=nearest(q.loc[q.scaffold_fold.ne(j),'canonical_smiles'],u.canonical_smiles)
 tests=[]
 for lab1,z in [('todas',q),('un_registro',q[q['count']==1]),('varios',q[q['count']>1]),('sim_lt04',q[q.cercana<.4]),('sim_04_a_06',q[(q.cercana>=.4)&(q.cercana<.6)]),('sim_ge06',q[q.cercana>=.6])]+[('pliegue_'+str(i),v)for i,v in q.groupby('scaffold_fold')]:
  if len(z)>=7:tests.extend(compare(z,lab1))
 df=pd.DataFrame(tests)
 dup=q[q['count']>1]
 f=dup['max']/dup['min']
 a=pd.DataFrame([dict(registros=len(x),estructuras=len(q),conectividades=q.base.nunique(),repetidas=len(dup),factor_mediano=f.median(),max=f.max(),mas2=(f>2).sum(),mas5=(f>5).sum(),corte=k,distinta=((dup['max']>=k)&(dup['min']<k)).sum(),minima=q.cercana.min(),mediana=q.cercana.median(),maxima=q.cercana.max())for k in [.2,.25]])
 rat=prepare(pd.read_excel(src/SRC,sheet_name='Table S5',header=2,engine='calamine'))
 u=pd.read_parquet(local/'revision_R71.parquet')
 cl=u[u.afectada].copy()
 smi={}
 for i,key0 in zip([1,2,3,4,5,7],[*FILES,'bbb_r7/r7_dcv_sstr_rph3a_candidates']):
  base=pd.read_parquet(lab/'results'/(key0+'.parquet'))
  inputs=base[{5:'bbb_clean_smiles',7:'smiles'}.get(i,'canonical_smiles')]
  j=cl.loc[cl.ronda.eq(i)]
  cl.loc[j.index,'s']=inputs.loc[j.fila].values
 require(cl.s.notna().all(),'faltan estructuras')
 cl['cercana']=nearest(q.canonical_smiles,cl.s)
 records=[]
 for tag,z in [(str(i),v)for i,v in cl.groupby('ronda')]+[('2_ger',cl[cl.ronda.eq(2)&cl.segun_proyecto.eq(True)]),('R3R4',cl[cl.ronda.isin([3,4])]),('R2R7',cl[cl.ronda.gt(1)])]:
  p=z.drop_duplicates('clave')
  v=p.cercana
  records.append(dict(panel=tag,n=len(p),misma=p.clave.isin(q.clave).sum(),base=p.base.isin(q.base).sum(),mediana_sim=v.median(),p25=v.quantile(.25),p75=v.quantile(.75),menor04=v.lt(.4).sum(),mayor06=v.ge(.6).sum(),pred_mediana=p.pred_kpuu.median()))
 records.append(dict(panel='S5_rata',n=len(rat),misma=rat.clave.isin(q.clave).sum(),base=rat.base.isin(q.base).sum()))
 b=pd.DataFrame(records)
 p=pd.read_parquet(lab/'results/bbb/approved_drugs_bbb_scored_r2.parquet')
 valid=p.bbb_domain_flag.eq('small_molecule_in_domain')&p.pred_p_bbb.ge(.50)&p.pred_kpuu.ge(.20)&p.cns_mpo.ge(3.)
 reg=[]
 for prev,s,ex in [('R2',p.is_cns_penetrant_r2,True),('R2_sin_veto',corrected_gate(p,2),True),('R2_sin_excepciones',valid,False)]:
  for tag,k in [('todos',s),('con_filtro',s&p.is_geriatrically_viable_r2),('nuevos_con_filtro',s&p.is_geriatrically_viable_r2&~p.is_cns_penetrant_r2)]:
   t=p[k]
   reg.append(dict(regla=prev,grupo=tag,n=len(t),alertas=t.black_box_warning.eq(True).sum(),excepciones=t.verified_human_csf_kpuu_override.eq(True).sum(),no_aprobado=t.fda_or_ema_approved.eq(False).sum()))
 for name,d in [('oof',df),('versiones',a),('solapamiento',b),('excepciones',pd.DataFrame(reg))]:
  d.to_csv(out/('r71_kp_'+name+'.tsv'),sep='\t',index=False)
 print(df.query('corte==0.25').head(6).round(3).to_string(index=False),flush=True)
 print(a.to_string(index=False),flush=True)
 print(b.round(3).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
