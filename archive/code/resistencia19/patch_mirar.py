from patch_adquirir import *
import rdata
if __name__=='__main__':
 print('paquete',rdata.__version__,flush=True)
 a=pd.read_csv(PDIR/'LeeDalley_manuscript_metadata_v2.csv');print(a.shape)
 for k in ['Revised_subclass_label','subclass_label','condition','condition2','Has_ephys','disease_category']:print(k,a[k].value_counts().to_dict())
 print(a.Donor.nunique());print(pd.read_csv(PDIR/'LeeDalley_ephys_fx.csv').shape)
 print(pd.read_csv(PDIR/'vgic_genes.csv').head(2).to_string(index=False))
 for i in [1,2]:
  o=rdata.read_rda(PDIR/f'complete_patchseq_data_sets{i}.RData')
  print(i,list(o.keys()))
  for k,t in o.items():
   print(k,type(t),getattr(t,'shape',None))
   if isinstance(t,dict):print(list(t)[:9])
   if isinstance(t,pd.DataFrame):print(t.columns.tolist()[:22],t.iloc[:2,:4].values.tolist())
   if hasattr(t,'coords'):print(str(t.coords)[:395])
