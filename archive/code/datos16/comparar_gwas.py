from integrar_sea import *
import zipfile,io,openpyxl as ex
with zipfile.ZipFile('genetica/awaa209_supplementary_data.zip') as archive:
 x=next(n for n in archive.namelist() if n.endswith('xlsx'))
 w=ex.load_workbook(io.BytesIO(archive.read(x)),read_only=True,data_only=True)
 cols=['SNP','CHR','BP','MAF']+[a+'_'+b for a in ('autopsy','PET','meta') for b in ('B','SE','P','N')]
 li=[]
 for k in ('S12','S13','S14','S15'):
  sheet=w[k]
  rows=list(sheet.iter_rows(min_row=7,max_col=16,values_only=True))
  t=pd.DataFrame(rows,columns=cols).dropna(subset=['CHR','BP','meta_P'])
  t['tabla']=k
  t['muestra']='todos' if k in ['S12','S13'] else 'sin_deterioro'
  t['fenotipo']='residual' if k in ['S12','S14'] else 'combinado'
  li.append(t)
  print(k,len(t),t.meta_P.min(),t.meta_P.max(),t.meta_B.notna().sum(),flush=True)
 a=pd.concat(li,ignore_index=True)
 write(a,'genetica_coeficientes_publicados.tsv')
key=(a.CHR*10**9+a.BP).astype('int64').to_numpy()
assert a.BP.max()<10**9
targets=np.unique(key)
comparaciones=[]
for p in Path('genetica').glob('Meta*.txt'):
 sel=[]
 name=p.name.split('.')[1].replace('_b37_p-valueonly','')
 for chunk in pd.read_csv(p,sep=' ',chunksize=400000,usecols=['CHR','BP','P']):
  keep=chunk.CHR*10**9+chunk.BP
  sel.append(chunk.loc[keep.isin(targets)])
 filtered=pd.concat(sel,ignore_index=True)
 for k,t in a.groupby('tabla'):
  c=t.reset_index(drop=True).reset_index().merge(filtered,on=['CHR','BP'],how='left')
  c['aprox']=np.isclose(c.meta_P,c.P,atol=0,rtol=0.005)
  m=c.groupby('index').aprox.any()
  comparaciones.append([k,name,len(t),c.loc[c.P.notna(),'index'].nunique(),int(m.sum())])
 print(name,len(filtered),flush=True)
comp=pd.DataFrame(comparaciones,columns=['tabla','archivo','filas_publicadas','posicion_presente','p_coincide_rel_0.005'])
print(comp.pivot(index='tabla',columns='archivo',values='p_coincide_rel_0.005').to_string())
write(comp,'genetica_cotejo.tsv')
