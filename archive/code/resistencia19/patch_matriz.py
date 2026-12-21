from patch_mirar import *
FEATURES=['fi_fit_slope','rheobase_i','width_rheo','input_resistance','tau','adapt_mean']
def matrix():
 parts=[]
 for i in [1,2]:
  o=rdata.read_rda(PDIR/f'complete_patchseq_data_sets{i}.RData')
  dat=o[f'datPatch{i}'].to_pandas().T
  parts.append(dat)
 assert parts[0].columns.equals(parts[1].columns)
 x=pd.concat(parts)
 print('matriz',x.shape,x.index.nunique(),x.columns.nunique(),flush=True)
 a=pd.read_csv(PDIR/'LeeDalley_manuscript_metadata_v2.csv');a.columns=a.columns.str.strip()
 e=pd.read_csv(PDIR/'LeeDalley_ephys_fx.csv')
 print('metadatos',a.shape,a.specimen_id_x.nunique(),a.patched_cell_container.nunique())
 print('registro',e.shape,e.specimen_id.nunique())
 print('coinciden',len(a[a.patched_cell_container.isin(x.index)]),len(a[a.specimen_id_x.isin(e.specimen_id)]))
 print('en rdata',o['metaPatch'].columns.tolist()[-21:])
 print('rango',x.values.min(),x.values.max(),x.dtypes.iloc[0],x.iloc[:3,10:22].to_numpy())
 print('suma',x.sum(axis=1).quantile([0,.1,.5,.9,1]).tolist())
 print('positivo',(x>0).sum(axis=1).quantile([0,.1,.5,.9,1]).tolist())
 print('meta',a.Genes_Detected.quantile([0,.1,.5,.9,1]).tolist())
 print('duplicadas',a[a.specimen_id_x.duplicated(keep=False)][['subclass_label','condition']].to_dict(),x.index.duplicated().sum())
 print('meta-x',len(set(a.patched_cell_container)-set(x.index)), 'x-meta',len(set(x.index)-set(a.patched_cell_container)))
 print('sst',x['SST'].quantile([0,.1,.5,.9,1]).tolist())
 print('ncanales',pd.read_csv(PDIR/'vgic_genes.csv')['HGNC symbol'].isin(x.columns).sum())
 x.to_numpy().astype('float32').tofile(PDIR/'exp.bin')
 np.savez_compressed(PDIR/'nombres.npz',genes=x.columns.to_numpy(dtype=str),cells=x.index.to_numpy(dtype=str))
 o['metaPatch'].reset_index(drop=True).to_csv(PDIR/'metaPatch.tsv',sep='\t',index=False)
if __name__=='__main__':matrix()
