"""Lectura local de la instantánea pública ChEMBL, sin subir las moléculas del proyecto.
Los índices de SQLite permiten omitir el texto de los ficheros mol. No emparejar por orden.
"""
from pathlib import Path
import json,time,sys,os,re
import pandas as pd,numpy as np
from r71_base import connect,SHA
SHA_DB='4be13df3b68e25dcd0bff44bf094033b5aebe98f415acdc8c1cdf380e0c15142'
def op(path):
 if os.environ.get('R72_BASE_LECTURA'):path=Path(os.environ['R72_BASE_LECTURA'])
 data=json.loads((path/'fuente.json').read_text(encoding='utf-8-sig'))
 file=path/'chembl_37.db'
 assert data['sha256']==SHA_DB and data['archive_sha256']==SHA and file.stat().st_size==30480314368
 c=connect(file)
 c.execute('PRAGMA cache_size=-262144')
 assert c.execute("SELECT COUNT(*) FROM version WHERE name='ChEMBL_37'").fetchone()[0]==1
 return c
def put(df,p):
 tmp=p.with_suffix('.nuevo.parquet')
 df.to_parquet(tmp,index=False,compression='zstd')
 tmp.replace(p)
 print(p.name,len(df),p.stat().st_size,flush=True)
def frame(c,s,args=()):
 return pd.read_sql_query(s,c,params=args)
def covers(c,table,index,value):
 query=f'select rowid rid,{value} from {table} indexed by {index}'
 assert 'COVERING INDEX'in c.execute('explain query plan '+query).fetchone()[-1]
 print(table,value,flush=True)
 x=frame(c,query).set_index('rid').sort_index()
 assert x.index.is_unique
 return x
def keys(c,path):
 p=path/'claves.parquet'
 if not p.exists():
  x=covers(c,'compound_structures','compound_structures_pk','molregno')
  x=x.join(covers(c,'compound_structures','idx_cmpdstr_stdkey','standard_inchi_key'),validate='1:1')
  x=x.reset_index(names='estructura_rid')
  d=frame(c,'select molregno,chembl_id,pref_name from molecule_dictionary NOT INDEXED')
  h=frame(c,'select molregno,parent_molregno from molecule_hierarchy NOT INDEXED')
  assert x.molregno.isin(d.molregno).all()
  y=d.merge(x,on='molregno',how='left',validate='1:1').merge(h,on='molregno',how='left',validate='1:1')
  y['estructura_rid']=y.estructura_rid.astype('Int64')
  y['parent_molregno']=y.parent_molregno.fillna(y.molregno).astype('int64')
  assert not y.standard_inchi_key.dropna().duplicated().any()
  put(y,p)
 return pd.read_parquet(p)
def docs(c,path):
 for name,query in [('docs','select doc_id,year,pubmed_id,doi,chembl_id,journal,title,doc_type from docs NOT INDEXED'),
                    ('dianas','select tid,chembl_id,pref_name,target_type,organism from target_dictionary NOT INDEXED')]:
  if not (path/(name+'.parquet')).exists():
   data=frame(c,query)
   if 'pubmed_id'in data:data['pubmed_id']=data.pubmed_id.astype('Int64')
   put(data,path/(name+'.parquet'))
def fmt():
 return 'activity_id,assay_id,doc_id,record_id,molregno,standard_relation,standard_value,standard_units,standard_flag,standard_type,activity_comment,data_validity_comment,potential_duplicate,standard_upper_value,src_id,type,relation,value,units,standard_text_value,text_value,action_type'
def kpuu(c,path):
 p=path/'kp_registros.parquet'
 if not p.exists():
  a=frame(c,'select '+fmt()+' from activities where standard_type in (?,?)',('K(p,uu,brain)','K(p,uu,CSF)'))
  assert len(a)==1309
  put(a,p)
 return pd.read_parquet(p)
def assays(c,path):
 p=path/'ensayos.parquet'
 if p.exists():return
 query='select assay_id,doc_id,description,assay_type,assay_test_type,assay_category,assay_organism,assay_tissue,assay_cell_type,tid,chembl_id,confidence_score from assays NOT INDEXED'
 import pyarrow as pa,pyarrow.parquet as pq
 tmp=p.with_suffix('.nuevo.parquet')
 with pq.ParquetWriter(tmp,pa.schema([(k,pa.int64() if k in ['assay_id','doc_id','tid','confidence_score']else pa.string())for k in query[7:].split(' from ')[0].split(',')]),compression='zstd')as f:
  for piece in pd.read_sql_query(query,c,chunksize=90000):
   f.write_table(pa.Table.from_pandas(piece,schema=f.schema,preserve_index=False))
 assert pq.ParquetFile(tmp).metadata.num_rows==1970438
 tmp.replace(p)
 print(p.name,p.stat().st_size,flush=True)
if __name__=='__main__':
 p=Path(sys.argv[1])
 c=op(p)
 kpuu(c,p)
 keys(c,p)
 assays(c,p)
 docs(c,p)
 c.close()
