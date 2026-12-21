from pv_sub_especifico import *
from mito_complejos import harmonize,getgenes
from pathlib import Path
import csv
def go():
 rows=[]
 for y in YEARS:
  d,a,b,names=sourcepl(y)
  v=pd.concat([a.loc[d.index[d.alta]],b.loc[d.index[d.alta]]],ignore_index=True)
  full=v.dropna(axis=1);full=full.loc[:,full.std()>1.e-10]
  t,m=harmonize(full,names.reindex(full.columns),'exacta')
  idx=t.columns
  dd,p,h=plprep(y,'placas')
  assert np.allclose(t.to_numpy(),pd.concat([p,h]).to_numpy())
  q=m.dropna()
  rows.append(pd.DataFrame(dict(serie=str(y),acceso=q.index,gen=q.values)))
  print(y,len(t),len(idx),len(q),flush=True)
 for k in ['banner','rosmap']:
  t,m=getgenes(k)
  d,z,cc,versions=gen(k)
  assert t.shape==z.shape and np.allclose(t[z.columns],z)
  q=m.dropna()
  assert pd.Index(q.unique()).isin(t.columns).all()
  rows.append(pd.DataFrame(dict(serie=k,acceso=q.index,gen=q.values)))
  print(k,len(t),len(t.columns),len(q),flush=True)
 a=pd.concat(rows,ignore_index=True);assert not a.duplicated(['serie','acceso']).any()
 save(a,'pv_sub_humanas')
 h=homology()
 j=h[h.index.isin(set.union(*[set(df.index)for df in readprofiles()]))]
 save(pd.DataFrame(dict(mouse=j.index,human=j.values)),'pv_sub_mgi')
 files=[]
 for f in [F/'13195_2026_2187_MOESM5_ESM.xlsx',F/'401_2025_2844_MOESM10_ESM.xlsx',F/'40478_2022_1356_MOESM1_ESM.xlsx',C/'41593_2021_999_MOESM3_ESM.xlsx']+sorted(F.glob('PXD081647_LCM*.xlsx'))+sorted(F.glob('*41380_2025_3217_MOESM[24]*.xlsx')):
  with Path(str(f)+'.origen.tsv').open(encoding='UTF8')as g:s=next(csv.DictReader(g,delimiter='\t'))
  assert s['fichero']==f.name and int(s['bytes'])==f.stat().st_size
  files.append(s)
 assert len(files)==10
 save(files,'pv_sub_fuentes')
 print(len(j),len(files),flush=True)
if __name__=='__main__':go()
