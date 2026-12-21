from integrar_sea import *
import re,gzip,csv,zipfile
def glia():
 t=pd.read_excel(next(Path('complementos').glob('41591*_MOESM4_*.xlsx')))
 assert t.Sample_ID.nunique()==len(t)==44
 t['etiqueta_auxiliar']=t.phenotype
 for pat,name in [('AD Demented','CEN_AD_titulo'),('Resilient','CEN_resiliente_titulo')]:
  sel=(t.Cohort=='CEN')&t['*title'].str.contains(pat)
  assert sel.sum()==10
  t.loc[sel,'etiqueta_auxiliar']=name
 write(t,'VIB_donantes.tsv')
 write(t.groupby(['Cohort','etiqueta_auxiliar'])[['Sample_ID','Braak Stage','Braak LB','Thal Abeta','TDP43','CDR','Reisberg','MMSE']].count().reset_index(),'VIB_cobertura.tsv')
 for c in ['Braak Stage','Braak LB','Thal Abeta','TDP43','CDR','Reisberg','MMSE']:
  print(c,t[c].dropna().unique().tolist()[:15])
def gse():
 v=[]
 for p in Path('complementos').glob('GSE263*.gz'):
  meta={}
  with gzip.open(p,'rt',errors='replace') as f:
   for row in csv.reader(f,delimiter='\t'):
    if not row:continue
    if row[0]=='!Sample_characteristics_ch1':
     for j,s in enumerate(row[1:]):
      if ': ' not in s:continue
      k,vv=s.split(': ',1)
      meta.setdefault(k,[None]*(len(row)-1))[j]=vv
    if row[0]=='!Sample_geo_accession':meta['GSM']=row[1:]
    if row[0]=='!Sample_title':meta['titulo']=row[1:]
  t=pd.DataFrame(meta);t['origen']=p.name;v.append(t)
 a=pd.concat(v,ignore_index=True)
 print('GSE263468',len(a),a.subject.nunique(),a['brain.region'].nunique(),a.columns.tolist())
 assert a['brain.region'].nunique()==3 and a.GSM.is_unique and a['apoe class'].isna().sum()==1
 q=a.groupby('subject')[['apoe class','braak.stage','disease.group','amyloid','pmi.hr.']].nunique().gt(1)
 a['discordancia']=a.subject.map(q.any(axis=1))
 a['subject_titulo']=a.titulo.str.extract('Subject:([0-9]+)')[0]
 a['titulo_incoherente']=a.subject_titulo.ne(a.subject)
 assert a.titulo_incoherente.sum()==1 and a.loc[~a.titulo_incoherente].groupby('subject')['braak.stage'].nunique().max()==1
 print('GSE263468 duplicados discrepantes',q.sum().to_dict())
 write(a,'GSE263468_muestras.tsv')
def mt():
 t=pd.read_csv('mit/Supplementary_Table_1_sample_metadata.tsv',sep='\t')
 assert all(t.groupby('subject')[['pathAD','clinicalDiag','age_death','msex']].nunique().max()==1)
 a=t.groupby('subject').agg(patologia=('pathAD','first'),diagnostico=('clinicalDiag','first'),n_regiones=('region','nunique'),regiones=('region',lambda x:'|'.join(sorted(set(x))))).reset_index()
 write(a,'MIT_multirregion_personas.tsv')
 k=pd.read_csv(out/'proteinas_BA6_BA37.tsv',sep='\t')
 print('ID duplicados',k.loc[k.duplicated(['region','ProteinID']),'ProteinID'].unique())
 print('Proteomica',k.groupby('region').size())
def panel_hip():
 for numero in (7,9):
  p=next(Path('sea/validacion_externa/Hipocampo').glob('*_MOESM'+str(numero)+'_ESM.xlsx'))
  t=pd.read_excel(p,header=None)
  print(numero,t.shape,str(t.head(2).values)[:170])
if __name__=='__main__':glia();gse();mt();panel_hip()
