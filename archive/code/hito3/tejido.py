from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
b=P/'fuentes';out=P/'entrada';out.mkdir(exist_ok=True)
pre='SNAP25 STX1A STX1B VAMP2 STXBP1 SYT1 SYP SYN1 CPLX1 SV2A UNC13A RAB3A'.split()
post='DLG4 DLG3 SHANK1 SHANK2 SHANK3 HOMER1 HOMER2 DLGAP1 CAMK2A GRIA1 GRIA2 GRIN1 GRIN2A GRIN2B'.split()
def king():
 a=pd.read_csv(b/'File King_et_al_All_data.csv',encoding='latin1',low_memory=False)
 a=a.loc[a.Cohort=='LBC'].copy()
 d={'Age_Years':'edad','Sex':'sexo','Braak_Stage':'braak','Thal_Amyloid_Phase':'thal','Dementia_Diagnosis':'dementia','LBC_age_adjusted_mht1947':'mht11','LBC_age_adjusted_mht_mean_w1_w3':'mht70','LBC_age_adjusted_mht_w1':'mht1','LBC_age_adjusted_mht_w3':'mht3','LBC_Last_g':'g','PMI_Hours':'pmi'}
 group=a.groupby('SD_Number')
 assert (group[list(d)].nunique()<=1).all().all()
 t=group[list(d)].first().rename(columns=d)
 t['mujer']=(t.sexo=='F').astype(int)
 t['dem']=(t.dementia=='Y').astype(int)
 t=t.drop(columns=['dementia','sexo'])
 for reg,s in [('BA2021','t'),('BA17','v')]:
  g=a.loc[a.Region==reg].groupby('SD_Number')
  u=g.mean(numeric_only=True)
  t['n_'+s]=g.PSDSyph_PairedDensity.count()
  t['pre_'+s]=u.Syph_Density/1e6;t['post_'+s]=u.PSD95_Density/1e6
  t['par_'+s]=(u.PSDSyph_PairedDensity+u.SyphPSD_PairedDensity)/2e6
  t['total_'+s]=(t['pre_'+s]+t['post_'+s])/2
  t['frac_'+s]=t['par_'+s]/t['total_'+s]
  t['ab_'+s]=np.log1p(u.AB_Burden)
  t['pt_'+s]=np.log1p(u.PTau_Burden)
  t['grosor_'+s]=u.Cortical_Thickness
  t['columna_'+s]=t['par_'+s]*t['grosor_'+s]/1000
  z=a.loc[(a.Region==reg)&(a.PSDSyph_PairedDensity.notna())].copy()
  z['observadorB']=(z.AT_Experimenter=='B').astype(float)
  z['anticuerpo_old']=(z.PSD95_Antibody=='Old').astype(float)
  for col in ['observadorB','anticuerpo_old']:t[col+'_'+s]=z.groupby('SD_Number')[col].mean()
 t.insert(0,'id',['L%02d'%(j+1) for j in range(len(t))])
 t.to_csv(out/'lothian.csv',index=False)
 print('LBC',len(t),t.iloc[:,:13].count().to_dict(),t[['mht1','mht3']].isna().value_counts())
 k=pd.read_csv(b/'File_King_et_al_All_omic_data.csv',usecols=lambda i:('Better' in i and ('_p.' in i or '_ratio' in i or '.padj' in i)) or i in ['gene','gene_name','protein_id'],encoding='latin1',low_memory=False)
 # Conservar los valores originales de la comparación ya publicada, con control múltiple de la fuente.
 rec=[]
 for reg in ['BA20','BA17']:
  for material in ['SNp','THp']:
   prefix='HA_'+material+'_'+reg+'_Better_vs_Worse'
   rec.append(dict(region=reg,fraccion=material,n_arn=k[prefix+'.padj'].count(),arn_q05=(k[prefix+'.padj']<.05).sum(),n_prot=k[prefix+'_p.adj'].count(),prot_q05=(k[prefix+'_p.adj']<.05).sum(),min_q=k[prefix+'_p.adj'].min(),nominal=(k[prefix+'_p.val']<.05).sum()))
 pd.DataFrame(rec).to_csv(out/'omica_resumen.csv',index=False)
 cols=['gene','gene_name','protein_id']+[i for i in k if i.startswith('HA_SNp_BA20')]
 k.loc[k['HA_SNp_BA20_Better_vs_Worse_p.adj'].notna(),cols].to_csv(out/'proteinas.csv',index=False)
 print(pd.DataFrame(rec).to_string(index=False))
def rna():
 f=P.parent/'hito'/'entrada'
 arr=np.load(f/'arn.npz')
 genes=arr['genes'].astype(str)
 ix=np.isin(genes,pre+post)
 print('Ausentes',set(pre+post)-set(genes))
 for cohort,tag in [('seattle','sea'),('mount','mount'),('kentucky','ken')]:
  d=pd.read_csv(f/(cohort+'.csv'))
  assert np.array_equal(d.id,arr['ids_'+tag])
  mat=arr[tag][:,ix].astype(float)
  if tag=='sea':
   mat=np.log2(1+1e6*mat/d.umis.to_numpy()[:,None])
   d=d[['id','edad','mujer','estudios','act','casi','memoria','braak','thal','cerad','late','lewy','microinfartos','arteriolas','caa','pmi','rin','umis']+[p+'_'+r for p in ['tau','ab'] for r in ['MTG','HIP','DFC','STG']]]
  d=pd.concat([d,pd.DataFrame(mat,columns=genes[ix])],axis=1)
  if tag=='sea':d=d[d.act==1]
  assert not d.isna().any().any(),d.isna().sum()
  print(cohort,len(d),d[genes[ix]].std().min())
  d.to_csv(out/(cohort+'.csv'),index=False)
if __name__=='__main__':king();rna()
