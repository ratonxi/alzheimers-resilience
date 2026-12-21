from r71_archivo import *
def ids(path,inst,out):
 b=pd.read_parquet(inst/'estado_evidencia_71.parquet')
 b=b[~b.virtual].copy()
 m=pr(path,'historicas')
 w=m[m.standard_inchi_key.notna()]
 lookup=w.set_index('standard_inchi_key')
 byid=m.set_index('chembl_id')
 d=b.copy()
 d['estructura_registrada']=d.clave.map(lookup.molregno)
 d['mismo_id']=d.clave.map(lookup.chembl_id)
 d['clave_id']=d.id_chembl.map(byid.standard_inchi_key)
 d['padre_ch']=d.clave.map(lookup.parent_molregno)
 d['padre_id']=d.id_chembl.map(byid.parent_molregno)
 d['match']=np.select([d.id_chembl.isna(),d.clave_id.isna(),d.clave.eq(d.clave_id),d.padre_ch.eq(d.padre_id),d.padre.eq(d.clave_id),d.base.eq(d.clave_id.str.slice(0,14))],
                    ['sin_id','id_sin_clave','exacta','parental','otro_padre','conectividad'],default='distinta')
 d['alcance']=np.select([d.mismo_id.notna(),d.padre.isin(lookup.index)],['exacta','por_padre'],default='ausente')
 put(d,path/'segun_clave.parquet')
 g=d.groupby(['ronda','revisar_por_cambio','alcance','match'],as_index=False).agg(filas=('fila','size'),claves=('clave','nunique'))
 g.to_csv(out/'r71_bd_coincidencia.tsv',sep='\t',index=False)
 print(pd.crosstab(d.ronda,d.match,dropna=False),flush=True)
 x=d[d.revisar_por_cambio]
 print(pd.crosstab(x.ronda,x.match,dropna=False),flush=True)
 return d
def merge(q,v,doc,t):
 u=q.merge(v.rename(columns={'chembl_id':'ensayo','doc_id':'ensayo_doc_id'}),on='assay_id',validate='m:1')
 print('Ensayo y actividad con documento distinto',len(u),u.ensayo_doc_id.ne(u.doc_id).sum(),flush=True)
 u=u.merge(t.rename(columns={'chembl_id':'codigo_diana','pref_name':'diana_ch'}),on='tid',how='left',validate='m:1')
 z=u.merge(doc.rename(columns={'chembl_id':'documento'}),on='doc_id',how='left',validate='m:1')
 assert z.activity_id.is_unique
 return z
def sample(path,d):
 m=pr(path,'historicas');v=pr(path,'posibles');doc=pr(path,'docs');t=pr(path,'dianas')
 records=pr(path,'historico_registros')
 q=records[records.molregno.isin(m.molregno)].merge(m,on='molregno',validate='m:1')
 print('Consulta amplia',len(q),flush=True)
 relevant=merge(q,v,doc,t)
 put(relevant,path/'amplia.parquet')
 lab=pr(path,'kp_registros')
 k=records[records.standard_type.isin(KP)]
 assert np.array_equal(np.sort(k.activity_id),np.sort(lab.activity_id))
 # Independent extraction of all activities of all records under review, even if not selected by keywords.
 sub=set(d.loc[d.revisar_por_cambio,'padre_ch'].dropna())
 s=q[q.parent_molregno.isin(sub)]
 rem=pr(path,'ensayos',filters=[('assay_id','in',s.assay_id.unique().tolist())])
 y=merge(s,rem,doc,t)
 assert len(y)==len(s)
 put(y,path/'todas_revision.parquet')
 lab=lab.merge(pr(path,'kp_smiles'),on='molregno',validate='m:1')
 z=merge(lab,pr(path,'ensayos',filters=[('assay_id','in',lab.assay_id.unique().tolist())]),doc,t)
 assert len(z)==1309
 put(z,path/'kp_completo.parquet')
if __name__=='__main__':
 path,inst,out=map(Path,sys.argv[1:])
 d=ids(path,inst,out)
 sample(path,d)
