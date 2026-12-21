from r8_predecir import *
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
P='bbb_combined_cls';L='b3db_logbb'
IDC={'E':('raw/B3DB_classification_external.tsv','84940d866f7cb53b361c38e787143c20b65641b57040006e020609f9d6f242cf'),
  'B':('processed/b3db_cls.parquet','8400ab299705222c0da31adb1369f87a7c4f416c4ee7c97bbec33f304ff50fef'),
  'T':('processed/bbb_combined_cls.parquet','85949ea4967be330d9f65d2904f4dba8a30936f8bdd5788e1f857b7f2ebc331d')}
def source3(home,k):
    name,pin=IDC[k];path=home/'data/bbb'/name
    need(digest(path)==pin,'Cambios en '+name)
    return pd.read_parquet(path)if name.endswith('parquet')else pd.read_csv(path,sep='\t')
def attach(home,base):
    r=source3(home,'T');d=source3(home,'B')
    t=pd.read_parquet(base/'modelos_limites'/('interno_'+P+'.parquet'))
    for key in ('canonical_smiles','murcko_scaffold','scaffold_fold','y'):np.testing.assert_array_equal(t[key],r[key])
    t['source']=r.source
    t=t.merge(d[['canonical_smiles','group','reference','logBB','y']].rename(columns={'y':'src_y'}),on='canonical_smiles',how='left',validate='1:1')
    need((t.src_y.dropna()==t.y[t.src_y.notna()]).all(),'Etiquetas diferentes')
    t['grupo']=t.group.fillna('TDC')
    t['ref']=t.reference.fillna('TDC').apply(lambda r:'|'.join(sorted(set(x for x in str(r).split('|')if x))))
    return t
LFC=rdMolStandardize.LargestFragmentChooser()
UNC=rdMolStandardize.Uncharger()
def can(s):
    if not isinstance(s,str)or not s.strip():return ['','',-1,'','']
    m=Chem.MolFromSmiles(s)
    if not m:return ['','',-1,'','']
    n=len(Chem.GetMolFrags(m))
    m=UNC.uncharge(LFC.choose(m))
    sm=Chem.MolToSmiles(m,canonical=True,isomericSmiles=True)
    ik=Chem.MolToInchiKey(m)
    sc=MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False)or Chem.MolToSmiles(m,canonical=True,isomericSmiles=False)
    return sm,ik,n,sc,ik[:14]
def annotate3(y,key):
    t=pd.DataFrame([can(x)for x in y[key]],columns=['clean','ik','partes','scaf','con'])
    return pd.concat([y.reset_index(drop=True),t],axis=1)
def external(home,base):
    torch.set_num_threads(1);torch.set_num_interop_threads(1)
    e=annotate3(source3(home,'E'),'SMILES')
    e['y']=e['BBB+/BBB-'].map({'BBB+':1,'BBB-':0})
    need(e.y.notna().all()and e.logBB.isna().all()and len(e)==175,'Etiquetas externas')
    print('original',len(e),'partes',e.partes.value_counts().to_dict(),flush=True)
    r=e.loc[e.ik.str.len().eq(27)].reset_index(drop=True).copy()
    r['panel']='B3_E';r['row']=r['NO.']
    f=featurize_local(r.clean.to_list())
    a=infer(home,base,P,r,f)
    b=a.merge(r[['row','y','ik','con','partes','scaf','reference']],on='row',validate='1:1')
    q=attach(home,base)
    b['familia_vista']=b.scaf.isin(set(q.murcko_scaffold))
    b['base']=b.reference.eq('DrugBank')
    store_private(b,base/'estructura'/'externa_E.parquet')
    print('E cruces',b.groupby(['fold_con','base']).y.agg(['size','sum']).to_string())
if __name__=='__main__':external(Path(sys.argv[1]),Path(sys.argv[2]))
