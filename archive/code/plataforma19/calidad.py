from pathlib import Path
import pandas as pd,numpy as np
import pyarrow as pa,pyarrow.csv as pc,pyarrow.compute as cc
D=Path('res');D.mkdir(exist_ok=True)
src=Path('data/resiliencia_20261216/nucleos')
fn=next(src.glob('10regiones*annotation*'))
prev=Path('../datos16/sea/nucleos')
g=pd.read_csv(prev/'por_donante_region_supertipo_biblioteca.tsv',sep='\t')
maps=g.groupby(['library_prep','Donor ID','Brain Region']).n_final_csv.sum().reset_index()
print('bibliotecas',maps.library_prep.nunique(),len(maps),'con guiones',maps.library_prep.str.contains('-').sum(),flush=True)
cols=['exp_component_name','Class','Subclass','PassedInitial_QC','Used in analysis']
reader=pc.open_csv(fn,read_options=pc.ReadOptions(block_size=1024**2*16),convert_options=pc.ConvertOptions(include_columns=cols,column_types={col:pa.string() for col in cols}))
def group(meta):
 return meta.groupby(['library_prep','Used in analysis','identidad','PassedInitial_QC'],sort=False,observed=True).n.sum().reset_index()
tables=[]
for bt in reader:
 a=pa.Table.from_batches([bt]).combine_chunks()
 lib=cc.replace_substring_regex(a['exp_component_name'],pattern='^[^-]+-([^-]+)-.*$',replacement=r'\1')
 identity=cc.if_else(cc.equal(a['Subclass'],'Sst'),'Sst',cc.if_else(cc.starts_with(a['Class'],'Neuronal:'),'otra_neurona',cc.if_else(cc.equal(a['Class'],''),'sin_clase','no_neurona')))
 tab=pa.table({'library_prep':lib,'identidad':identity,'Used in analysis':a['Used in analysis'],'PassedInitial_QC':a['PassedInitial_QC'],'id':a['exp_component_name']})
 tables.append(tab.group_by(['library_prep','identidad','Used in analysis','PassedInitial_QC']).aggregate([('id','count')]).rename_columns(['library_prep','identidad','Used in analysis','PassedInitial_QC','n']).to_pandas())
v=group(pd.concat(tables))
assert v.n.sum()==8641342
v.to_csv(D/'seleccion_biblioteca.tsv.gz',sep='\t',index=False)
summary=v.groupby(['identidad','Used in analysis','PassedInitial_QC']).n.sum().reset_index()
print(summary.to_string(index=False),flush=True)
summary.to_csv(D/'seleccion_atlas.tsv',sep='\t',index=False)
print('lib sin cruce',v.loc[~v.library_prep.isin(maps.library_prep)].groupby('Used in analysis').n.sum())
print('ejemplo',v.library_prep.iloc[0])
assert maps.library_prep.is_unique
x=maps.merge(v[v['Used in analysis']=='True'].groupby('library_prep').n.sum(),on='library_prep',how='outer')
assert x.n_final_csv.eq(x.n).all()
A=v.merge(maps,on='library_prep',how='inner')
A.groupby(['Brain Region','Used in analysis','identidad','PassedInitial_QC']).n.sum().reset_index().to_csv(D/'seleccion_regiones.tsv',sep='\t',index=False)
a=A[A['Brain Region']=='MTG']
print('MTG',a.groupby(['identidad','Used in analysis']).n.sum())
p=pd.read_csv('../datos16/integrado/personas.tsv',sep='\t')[['id','Donor ID']]
m=a.groupby(['Donor ID','Used in analysis','identidad']).n.sum().reset_index()
w=m.merge(p,on='Donor ID',validate='m:1').drop(columns=['Donor ID'])
w.to_csv(D/'seleccion_MTG.tsv',index=False,sep='\t')
