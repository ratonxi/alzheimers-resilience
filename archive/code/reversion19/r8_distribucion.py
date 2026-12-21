from r8_datos import *
import re
def sql3():
    return """
    SELECT a.activity_id,a.assay_id,a.doc_id,a.standard_relation,a.standard_value,a.standard_units,
           a.standard_type,a.potential_duplicate,a.data_validity_comment,a.standard_flag,
           a.activity_comment,a.type,a.value,a.units,a.relation,a.molregno,
           b.chembl_id as assay,b.description,b.assay_type,b.assay_organism,b.assay_test_type,
           b.assay_cell_type,b.assay_tissue,b.doc_id AS assay_doc,
           d.year,d.doi,d.pubmed_id,d.chembl_id as doc,
           m.chembl_id AS chembl_id,t.standard_inchi_key AS ik0,t.canonical_smiles AS sm0,
           p.chembl_id AS parent,u.standard_inchi_key AS ik1,u.canonical_smiles AS smiles
    FROM activities a JOIN assays b ON a.assay_id=b.assay_id
      JOIN docs d ON a.doc_id=d.doc_id
      JOIN molecule_dictionary m ON m.molregno=a.molregno
      LEFT JOIN compound_structures t ON t.molregno=a.molregno
      LEFT JOIN molecule_hierarchy h ON a.molregno=h.molregno
      LEFT JOIN molecule_dictionary p ON h.parent_molregno=p.molregno
      LEFT JOIN compound_structures u ON u.molregno=h.parent_molregno
    WHERE a.standard_type IN ('BPR','Kp','Ratio AUC','Ratio','BBR','Log BB','logBB','Kbb',
                               'Drug uptake','B/P','Brain/Plasma','Brain/Blood concentration',
                               'AUC ratio','Ratio_Cmax_brain/plasma','Rel brain exposure')
      AND (lower(b.description) LIKE '%brain%' OR lower(b.description) LIKE '%logbb%'
           OR lower(b.description) LIKE '%log bb%')
      AND (lower(b.description) LIKE '%plas%' OR lower(b.description) LIKE '%blood%'
           OR a.standard_type in ('Log BB','logBB','Kbb','BPR','BBR'))
    ORDER BY a.activity_id
    """
def run(db,base):
    need(db.name=='chembl_37.db'and db.stat().st_size==30480314368,'Copia de ChEMBL')
    need(digest(db)==DB_SHA,'La copia de ChEMBL 37 no coincide')
    print('Fuente ChEMBL confirmada',flush=True)
    with contextlib.closing(sqlite3.connect(db.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)) as cn:
        cn.execute('PRAGMA query_only=ON')
        cn.execute('PRAGMA cache_size=-122880')
        cn.execute('PRAGMA temp_store=MEMORY')
        d=pd.read_sql_query(sql3(),cn)
    need(d.activity_id.is_unique,'Actividad repetida')
    print('Nº de actividades',len(d),'ensayos',d.assay_id.nunique(),'documentos',d.doc_id.nunique(),'compuestos',d.chembl_id.nunique(),flush=True)
    print('documentos distintos',d.doc_id.ne(d.assay_doc).sum())
    print(d.groupby('standard_type').size().sort_values(ascending=False).to_string())
    store_private(d,base/'distribucion'/'censo.parquet')
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
