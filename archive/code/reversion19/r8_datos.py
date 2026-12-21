from r8_base import *
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize
import sqlite3,contextlib
REFS={'r72_panel_publico.tsv':(RES,'72b9c334c2a1bbfb279820a70ef8d8cf3befc3a36dc05cd450678c193183980d'),
      'R71_jm0c02011_si_002.xlsx':(F,'14a3d297c4a3b5bdf18f8c500183cad02eedba14f6df05758f2bd10c935cea0e'),
      'PMC12587445__mp5c01065_si_002.xlsx':(F,'06ae53b432186a89dfd4c5a0be34f23de101780380a1a24f8023040c77cc2b03')}
DB_SHA='4be13df3b68e25dcd0bff44bf094033b5aebe98f415acdc8c1cdf380e0c15142'
UNC=rdMolStandardize.Uncharger()
def source(idx):
    name=list(REFS)[idx];base,sha=REFS[name]
    q=base/name;need(digest(q)==sha,'Revisar '+name)
    return q
def chemical(s):
    if not isinstance(s,str) or not s.strip():return ('','',-1)
    mol=Chem.MolFromSmiles(s)
    if not mol:return ('','',-1)
    frags=Chem.GetMolFrags(mol,asMols=True,sanitizeFrags=True)
    # A multi-component record is an observation to inspect, never an automatic assignment.
    if len(frags)!=1:return ('','',len(frags))
    m=UNC.uncharge(frags[0])
    return Chem.MolToSmiles(m,canonical=True,isomericSmiles=True),Chem.MolToInchiKey(m),1
def annotate(frame,col='SMILES'):
    a=frame.copy().reset_index(drop=True)
    z=pd.DataFrame([chemical(k)for k in a[col]],columns=['clean','ik','n_parts'])
    a=pd.concat([a,z],axis=1);a['con']=a.ik.str[:14]
    return a
def xls(sheet=0):
    if sheet==0:
        t=pd.read_excel(source(1),engine='openpyxl',sheet_name="Data for correction of Kp,brain",header=1)
    else:
        t=pd.read_excel(source(2),engine='openpyxl',sheet_name='Table S'+str(sheet),header=2)
    return annotate(t)
def lookup(p,ids):
    ids=sorted({x for x in ids if isinstance(x,str) and x.startswith('CHEMBL') and x[6:].isdecimal()})
    need(p.name=='chembl_37.db'and p.stat().st_size==30480314368,'Base de ChEMBL')
    frames=[]
    with contextlib.closing(sqlite3.connect(p.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)) as cn:
        cn.execute('PRAGMA query_only=ON')
        for i in range(0,len(ids),420):
            group=ids[i:i+420]
            sql="""SELECT m.chembl_id, m.pref_name original_name, a.canonical_smiles original_smiles, a.standard_inchi_key original_key,
                p.chembl_id parent_id,p.pref_name parent_name,b.canonical_smiles parent_smiles,b.standard_inchi_key parent_key
                FROM molecule_dictionary m LEFT JOIN molecule_hierarchy h ON m.molregno=h.molregno
                LEFT JOIN molecule_dictionary p ON h.parent_molregno=p.molregno
                LEFT JOIN compound_structures a ON m.molregno=a.molregno
                LEFT JOIN compound_structures b ON p.molregno=b.molregno WHERE m.chembl_id in ("""+','.join('?'*len(group))+')'
            frames.append(pd.read_sql_query(sql,cn,params=group))
    t=pd.concat(frames,ignore_index=True).sort_values('chembl_id').reset_index(drop=True)
    need(t.chembl_id.is_unique,'Parentales duplicados')
    return annotate(t,'parent_smiles')
def data(p,ids=()):
    y=pd.read_csv(source(0),sep='\t')
    need(y.activity_id.is_unique and y.observada.gt(0.).all()and y.chembl_id.nunique()==162,'Panel de actividades')
    ref=lookup(p,list(y.chembl_id)+list(ids))
    y=y.merge(ref,how='left',on='chembl_id',validate='m:1')
    need(y.ik.str.len().eq(27).all(),'Inspeccionar sales del panel')
    y['log_y']=np.log10(y.observada.to_numpy())
    x=y.groupby('chembl_id',as_index=False).agg(clean=('clean','first'),ik=('ik','first'),con=('con','first'),observed=('log_y','mean'),
             n_obs=('log_y','size'),docs=('documento','nunique'),old=('predicha','first'))
    return x,y,ref
def store_private(df,p):
    # Preserve censored assay strings (e.g. '< ...') verbatim, separate from numeric results.
    df=df.copy()
    for key in df.columns:
        if df[key].dtype==object:df[key]=df[key].astype('str')
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():pd.testing.assert_frame_equal(df.reset_index(drop=True),pd.read_parquet(p),check_exact=True)
    else:
        tmp=p.with_suffix('.nuevo.parquet')
        df.to_parquet(tmp,index=False)
        os.replace(tmp,p)
def run(home,p,out):
    need(digest(p)==DB_SHA,'La copia de ChEMBL 37 no coincide');print('SHA de ChEMBL OK',flush=True)
    b,*_=panels(home)
    x,y,ref=data(p,b.item_id)
    w=xls(0)
    for k,t in [('externa',x),('actividades',y),('parentales',ref),('watanabe',w)]:
        print(k,len(t),t.ik.nunique(),int(t.ik.eq('').sum()),flush=True)
        store_private(t,out/(k+'.parquet'))
    print('moleculas',x.shape,'externa coincide',y.parent_key.eq(y.ik).sum())
    for i in (1,2):
        t=xls(i)
        print(i,t.shape,t.n_parts.value_counts().to_dict(),t.Pgp_substrate.notna().sum(),t.BCRP_substrate.notna().sum())
        t=t[['PID','SMILES','Pgp_substrate','BCRP_substrate','clean','ik','con','n_parts']]
        store_private(t,out/f'Daood_{i}.parquet')
if __name__=='__main__':run(*[Path(t)for t in sys.argv[1:]])
