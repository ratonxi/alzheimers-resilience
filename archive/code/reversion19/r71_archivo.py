"""Vistas para revisión. Nunca transmite consultas químicas. Instantánea local de ChEMBL 37."""
from r71_indice import *
import pyarrow.parquet as pq,pyarrow as pa
KP=('K(p,uu,brain)','K(p,uu,CSF)')
def pr(path,name,**kw):return pd.read_parquet(path/(name+'.parquet'),**kw)
def historical(path,inst):
 b=pd.read_parquet(inst/'estado_evidencia_71.parquet')
 assert len(b)==13972 and b.virtual.sum()==6 and b.clave.notna().all()
 b=b[~b.virtual].copy()
 m=pr(path,'claves')
 match=m[m.standard_inchi_key.isin(set(b.clave)|set(b.padre))|m.chembl_id.isin(b.id_chembl.dropna())].copy()
 par=set(match.parent_molregno)
 fam=m[m.molregno.isin(par)|m.parent_molregno.isin(par)].copy()
 print('Estructuras históricas',len(b),b.clave.nunique(),'censo',len(fam),flush=True)
 x=fam.set_index('chembl_id').standard_inchi_key
 q=b.id_chembl.map(x)
 print('ID con otra clave o sin clave',((b.clave!=q)&b.id_chembl.notna()).sum(),flush=True)
 put(fam,path/'historicas.parquet')
 return fam
TERMS=r'p[- ]?(?:glyco|gp\b|gp[1a])|\bpg[- ]?p\b|multidrug[- ]?resistance|breast cancer resistance|\b(?:mdr|abc *[bg]|bcrp)\s*[- ]?\d*|blood[- /]*brain|\b(?:BBB|BBBM|BBBR|CSF|BBEC|BBMEC|CSFU|logBB|kp[-, _]*uu)\b|efflux|transport ratio|cerebrospin|brain|(?:mdck|caco|llc[-_ ]?pk|l[- ]?mdr)|bidirectional'
def index_assays(path):
 targets=pr(path,'dianas')
 tsel=targets[targets.pref_name.str.contains(TERMS,case=False,na=False)].tid.tolist()
 records=[]
 for chunk in pq.ParquetFile(path/'ensayos.parquet').iter_batches(batch_size=125000):
  d=chunk.to_pandas()
  # Pandas string backed by Arrow or Python. Same ASCII case folding for nomenclature here.
  adm=d.description.str.contains(TERMS,case=False,na=False)|d.tid.isin(tsel)
  records.append(d[adm])
 q=pd.concat(records,ignore_index=True)
 put(q,path/'posibles.parquet')
 return q
def restrict(c,path,m,s):
 dest=path/'historico_registros.parquet'
 if dest.exists():return
 known=set(m.molregno)
 possible=set(s.assay_id)
 # One pass over all activity rows. Keep historical compounds in every assay.
 # For other compounds retain the direct brain indicators and transport assays.
 vector=set(s.loc[s.description.str.contains(r'efflux|(?:mdck|caco|llc[-_ ]?pk|l[- ]?mdr)|bidirectional|ABCB1|ABCG2|BCRP|P[- ]?gp\b|multidrug resistance|breast cancer resistance|MDR1|p[- ]?glyco',case=False,na=False),'assay_id'])
 vector.update(s.loc[s.tid.isin([11398,100974]),'assay_id'])
 exposure=set(s.loc[s.description.str.contains('unbound|free|brain[- _/]?to|brain */|[^a-z]Kp[, _-]*uu|brain:|brain [-:]*plasma',case=False,na=False),'assay_id'])
 wide=vector|exposure
 print('Ensayos para comparación externa',len(wide),'en búsqueda amplia',len(possible),flush=True)
 count=0
 def keep(mol,assay,kind):
  nonlocal count
  count+=1
  return mol in known or assay in wide or kind in KP
 c.create_function('keep',3,keep)
 query='select '+fmt()+' from activities NOT INDEXED where keep(molregno,assay_id,standard_type)'
 ints='activity_id assay_id doc_id record_id molregno standard_flag potential_duplicate src_id'.split()
 nums='standard_value standard_upper_value value'.split()
 schema=pa.schema([(k,pa.int64()if k in ints else pa.float64()if k in nums else pa.string())for k in fmt().split(',')])
 tmp=dest.with_suffix('.nuevo.parquet')
 n=0
 with pq.ParquetWriter(tmp,schema,compression='zstd')as f:
  for piece in pd.read_sql_query(query,c,chunksize=60000):
   n+=len(piece)
   f.write_table(pa.Table.from_pandas(piece,schema=schema,preserve_index=False))
   if n%300000==0:print(n,'de',count,flush=True)
 assert count==24527044
 tmp.replace(dest)
 print('Final',dest.name,n,count,flush=True)
def extra_smiles(c,path):
 p=path/'kp_smiles.parquet'
 if p.exists():return
 k=pr(path,'kp_registros')
 m=pr(path,'claves',filters=[('molregno','in',k.molregno.unique().tolist())])
 to_get=np.array(m.estructura_rid,int)
 assert len(m)==k.molregno.nunique()
 # Read row numbers from a covering index and check matches by identifier separately.
 query='select rowid estructura_rid,canonical_smiles from compound_structures indexed by idx_cmpdstr_smiles'
 assert 'COVERING INDEX'in c.execute('explain query plan '+query).fetchone()[-1]
 rows=[]
 for t in pd.read_sql_query(query,c,chunksize=90000):
  rows.append(t[t.estructura_rid.isin(to_get)])
 x=m.merge(pd.concat(rows),on='estructura_rid',validate='1:1')
 assert len(x)==len(m)
 put(x,p)
if __name__=='__main__':
 path=Path(sys.argv[1])
 c=op(path)
 extra_smiles(c,path)
 m=historical(path,Path(sys.argv[2]))
 s=index_assays(path)
 restrict(c,path,m,s)
 c.close()
