from integrar_sea import *
import openpyxl as xl
rows=[]
for p in sorted(Path('complementos').glob('*.xlsx')):
 w=xl.load_workbook(p,data_only=True,read_only=True)
 for s in w.worksheets:
  it=s.iter_rows(max_row=5,values_only=True,max_col=9)
  first=' | '.join(' '.join(str(x).split()) for row in it for x in row if x is not None)
  rows.append([p.name,s.title,s.max_row,s.max_column,first[:220]])
 w.close()
write(pd.DataFrame(rows,columns=['archivo','hoja','filas_hoja','columnas_hoja','cabecera_o_primeros_valores']),'hojas_complementos.tsv')
print('\n'.join(s[0].split('_')[-2]+': '+s[1]+' '+str(s[2])+' '+s[4][:58] for s in rows if s[0].startswith('4358'))[:1080])
print([(s[0][:8],s[1],s[2]) for s in rows if not s[0].startswith('4358')][:9])
def tabla(p):return pd.read_csv(p,sep='\t')
mt=tabla('mit/individual_metadata_deidentified.tsv')
mr=tabla('mit/Supplementary_Table_1_sample_metadata.tsv')
print('MIT',mt.shape,mt.subject.nunique(),mr.shape,mr.subject.nunique(),mr.region.nunique(),len(set(mt.subject)&set(mr.subject)))
print('Cruce',mr.drop_duplicates('subject').groupby(['pathAD','clinicalDiag']).size().to_dict())
a=tabla(out/'mount_personas.tsv')
sel=a[(a['GPL96']==0)&a.elegible_anterior]
print('Mount n extra',len(sel),sel.select_dtypes(include='number').isna().sum().sum(),sel['clinical dementia rating'].to_list())
print(sel[['ph','average neuritic plaque density','sum of neurofibrillary tangles density in multiple brain regions']].head(2))
s=tabla(out/'personas.tsv')
print('Seattle',s['APOE Genotype'].value_counts(dropna=False).to_dict(),s.LATE.value_counts(dropna=False).to_dict(),s['Highest Lewy Body Disease'].value_counts(dropna=False).to_dict())
v=tabla(out/'visitas.tsv')
print('visitas',v.id.nunique(),v.groupby('id').size().describe().to_dict(),v.duplicated(['id','visit']).sum())
print('Uso espacio',sum(p.stat().st_size for p in Path('.').rglob('*') if p.is_file()))
