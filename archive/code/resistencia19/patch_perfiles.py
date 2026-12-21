from patch_matriz import *
def grab():
 a=pd.read_csv(PDIR/'LeeDalley_manuscript_metadata_v2.csv');a.columns=a.columns.str.strip()
 assert a.duplicated().sum()==1
 a=a.drop_duplicates().reset_index(drop=True)
 e=pd.read_csv(PDIR/'LeeDalley_ephys_fx.csv')
 ix=np.load(PDIR/'nombres.npz')
 x=np.memmap(PDIR/'exp.bin',dtype='float32',mode='r',shape=(len(ix['cells']),len(ix['genes'])))
 assert np.allclose(np.exp2(x.astype(float)).sum(axis=1)-x.shape[1],1e6,rtol=1.e-6)
 assert a.specimen_id_x.is_unique and e.specimen_id.is_unique
 assert set(a.patched_cell_container)==set(ix['cells']) and a.patched_cell_container.is_unique
 assert set(a[a.Has_ephys==True].specimen_id_x)==set(e.specimen_id)
 r=read(PDIR/'metaPatch.tsv')
 assert np.array_equal(a.set_index('patched_cell_container').loc[ix['cells']].specimen_id_x.to_numpy(),r.spec_id.to_numpy())
 chan=pd.read_csv(PDIR/'vgic_genes.csv')['HGNC symbol'].dropna().unique().tolist()
 assert len(chan)==145 and 'SST' not in chan
 genes=chan+['SST','GAD1','GAD2','PVALB','VIP','NPY']
 cols=pd.Index(ix['genes']).get_indexer(genes)
 assert min(cols)>=0
 u=pd.DataFrame(x[:,cols].astype(float),index=ix['cells'],columns=genes)
 a=a.join(u,on='patched_cell_container',validate='one_to_one')
 q=a.merge(e[['specimen_id']+FEATURES],left_on='specimen_id_x',right_on='specimen_id',validate='one_to_one')
 q['subtipo']=q.Transcriptomic_type;q['tipo']=q.Revised_subclass_label
 q['log_genes']=np.log(q.Genes_Detected)
 q['log_detectados']=np.log(pd.Series(np.sum(x>0,axis=1),index=ix['cells']).loc[q.patched_cell_container].to_numpy())
 q['cortical']=pd.to_numeric(q.Cortical_layer,errors='coerce')
 q['bloque']=q.condition2
 q['correcto']=np.isfinite(q[FEATURES]).all(axis=1)
 print('datos',q.shape,len(a),a.Donor.nunique(),q.Donor.nunique(),q.correcto.sum(),flush=True)
 assert not q[['Donor','subtipo','tipo','log_genes','SST','condition','condition2']].isna().any().any()
 q.to_parquet(PDIR/'datos.parquet',index=False)
 return q,chan
def readpatch():
 return pd.read_parquet(PDIR/'datos.parquet'),pd.read_csv(PDIR/'vgic_genes.csv')['HGNC symbol'].dropna().unique().tolist()
def samples(q):
 use=q.correcto
 for lab,ok in [('revisada',q.tipo=='SST'),('inicial',q.subclass_label=='SST'),('todas',np.ones(len(q),bool)),('agudo',(q.tipo=='SST')&(q.condition=='acute')),('cultivo',(q.tipo=='SST')&(q.condition=='culture')),('CALB1',(q.tipo=='SST')&q.subtipo.str.contains('CALB1')),('PVALB',q.tipo=='PVALB'),('VIP',q.tipo=='VIP'),('excluirChodl',(q.tipo=='SST')&~q.subtipo.str.contains('Chodl'))]:
  yield lab,q[ok&use].copy().reset_index(drop=True)
def summary(q):
 rows=[]
 for lab,t in samples(q):
  rows.append([lab,len(t),t.Donor.nunique(),t.subtipo.nunique(),t.Donor.value_counts().max(),(t.condition=='acute').sum(),(t.SST==0).sum(),*t.SST.quantile([.25,.5,.75]).tolist()])
 z=pd.DataFrame(rows,columns=['grupo','n','donantes','subtipos','max_n','agudas','sin_SST','p25','p50','p75'])
 save(z,'patch_cobertura');print(z.round(3).to_string(index=False))
if __name__=='__main__':summary(grab()[0])
