from integrar_sea import *
import csv, gzip, re, openpyxl, os, hashlib
def mount():
 tables=[]
 for n in ('96','97','570'):
  path=Path('../hito' if n!='97' else 'mount')/('GSE84422_'+n+'.gz')
  m={}
  with gzip.open(path,'rt',errors='replace') as f:
   for line in f:
    if line.startswith('!series_matrix_table_begin'):break
    if line.startswith('!Sample_geo_accession'):m['GSM']=next(csv.reader([line],delimiter='\t'))[1:]
    if line.startswith('!Sample_characteristics_ch1'):
     a=next(csv.reader([line],delimiter='\t'))[1:]
     name=a[0].split(': ')[0].lower()
     assert all(x.split(': ')[0].lower()==name for x in a)
     m[name]=[x.split(': ',1)[-1] for x in a]
   header=next(csv.reader([next(f)],delimiter='\t'))[1:]
   assert header==m['GSM']
  b=pd.DataFrame(m);b['plataforma']='GPL'+n
  tables.append(b)
 t=pd.concat(tables,ignore_index=True)
 assert not t.GSM.duplicated().any()
 write(t,'mount_muestras.tsv')
 k='subject id';r='brain region'
 meta=[c for c in t.columns if c not in ['GSM','plataforma',k,r,'tissue']]
 bad=t.groupby(k)[meta].nunique().gt(1)
 print('Mount discrepancias',bad.sum().loc[lambda t:t>0].to_dict(),flush=True)
 a=t.groupby(k)[meta].first().mask(bad)
 for s in tables:a[s.plataforma.iloc[0]]=s.groupby(k).size().reindex(a.index,fill_value=0)
 a['regiones']=t.groupby(k)[r].nunique()
 a['discordancia']=bad.any(axis=1)
 nu=lambda n:pd.to_numeric(a[n],errors='coerce')
 a['elegible_anterior']=((nu('braak neurofibrillary tangle score')>=3)&(nu('average neuritic plaque density')>0))
 write(a.reset_index(),'mount_personas.tsv')
 for q in tables+[t]:
  print(q.plataforma.unique(),len(q),q[k].nunique(),q[r].nunique(),len(q.drop_duplicates([k,r])),a.loc[q[k].unique(),'elegible_anterior'].sum(),flush=True)
 print(a.groupby(['GPL96','GPL97','GPL570']).size().sum(),flush=True)
def proteina():
 w=openpyxl.load_workbook('../pentraxin/NRN1_mmc11.xlsx',read_only=True,data_only=True)
 tables=[]
 for sh,reg in [(1,'BA6'),(2,'BA37')]:
  s=w.worksheets[sh]
  rows=s.iter_rows(min_row=3,values_only=True)
  cols=next(rows)
  df=pd.DataFrame(rows,columns=cols).dropna(subset=['ProteinID'])
  df.insert(0,'region',reg)
  df['gen']=df.ProteinID.str.split('|',regex=False).str[0]
  print(reg,len(df),df.ProteinID.nunique(),df.gen.nunique(),flush=True)
  tables.append(df)
 write(pd.concat(tables,ignore_index=True),'proteinas_BA6_BA37.tsv')
 s=w.worksheets[-1];rows=s.iter_rows(min_row=2,values_only=True)
 headers=next(rows); nr=0
 canais=[c for c in headers if re.fullmatch(r'b\d+\.\d+[NC]?',str(c))]
 print('canales',len(canais),'ejemplos',canais[:3],headers[25:31],flush=True)
 with gzip.open(out/'proteinas_TMT_sin_corregir.tsv.gz','wt',encoding='utf8',newline='',compresslevel=3) as f:
  wr=csv.writer(f,delimiter='\t');wr.writerow(headers)
  for line in rows:
   if not line[2]:continue
   wr.writerow(line);nr+=1
 print('cuantificados',nr,flush=True)
def gwas():
 summary=[]
 for p in Path('genetica').glob('Meta*.txt'):
  n=0;bad=0;small=0;lo=1
  for x in pd.read_csv(p,sep=' ',chunksize=250000,dtype={'CHR':str}):
   assert len(x.columns)==6
   v=x.P
   n+=len(x);bad+=int((~v.between(0,1)).sum());small+=int(v.lt(5e-8).sum());lo=min(lo,v.min())
  print(p.name,n,bad,small,lo,flush=True)
  summary.append((p.name,n,bad,small,lo))
 write(pd.DataFrame(summary,columns=['archivo','filas','p_invalida_o_ausente','filas_p_menor_5e-8','min_p']),'genetica_control.tsv')
if __name__=='__main__':mount();proteina();gwas()
