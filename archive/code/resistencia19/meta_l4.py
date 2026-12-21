from extra_l4 import *
def meta():
 with h5py.File(dst if dst.exists() else Remote(),'r') as h:
  for k in ['counts','spliced','unspliced','normalized']:
   g=h['layers'][k]
   print(k,g.attrs.get('shape'),g.attrs.get('encoding-type'),g['data'].dtype,g['data'][:6],g['indices'].shape)
  for key in ['Major_celltypes','author_annotation','Braak.stage','Donor','Assay','Disease.Group','Brain.Region','SORT','doublefinder','Amyloid','NP.Diagonis','Sex','Age']:
   x=pd.Series(readcol(h['obs'],key))
   print(key,x.dtype,x.nunique(),x.value_counts().head(15).to_dict() if key!='Donor' else '')
  for k in h['var']:
   print(k,h['var'][k][:3] if hasattr(h['var'][k],'shape') else str(h['var'][k]))
if __name__=='__main__':meta()
