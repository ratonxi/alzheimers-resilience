from pathlib import Path
import numpy as np,pandas as pd,sys
b=Path(__file__).resolve().parent
w=Path(sys.argv[1]) if len(sys.argv)>1 else b.parent/'hito'
raw=Path(sys.argv[2]) if len(sys.argv)>2 else b
d=b/'entrada';d.mkdir(exist_ok=True)
def main():
 t=pd.read_csv(w/'entrada/seattle.csv')
 g=pd.read_csv(w/'entrada/intervalos.csv')
 assert t.id.equals(g.id)
 dd=pd.read_excel(w/'donors.xlsx').set_index('Donor ID').sort_index()
 m=pd.read_excel(raw/'mri.xlsx').set_index('Donor ID').loc[dd.index]
 assert dd.index.is_unique and m.index.is_unique and (dd['Age at Death'].to_numpy()==t.edad.to_numpy()).all()
 s=t[['id','edad','mujer','estudios','act','casi','memoria','visitas','anos_visitas','demencia','adnc','braak','thal','cerad','late','lewy','microinfartos','arteriolas','caa','pmi','ph','rin','APOE4']].copy()
 s['meses']=g.meses;s['n_micro']=g.total_micro
 s['sa']=(dd['Severely Affected Donor']=='Y').astype(int).to_numpy()
 s['masa']=pd.to_numeric(dd['Fresh Brain Weight'],errors='coerce').to_numpy()
 q=pd.read_excel(w/'qPath.xlsx',sheet_name='Travaglini 2026 (multi-region)')
 names={'dens_at8':'number of AT8 positive cells per area','tau':'percent AT8 positive area','ab':'percent 6e10 positive area','neu':'number of NeuN positive cells per area','tam':'average NeuN positive cell area','area':'percent NeuN positive area','nucleo':'number of Hematoxylin positive nuclei per area'}
 for reg in ['HIP','MTG','STG','DFC','MEC','V1C','ESOC']:
  y=q[q['brain region']==reg].set_index('Donor ID').reindex(dd.index)
  for pref,n in names.items():
   if y[n].isna().all():continue
   s[pref+'_'+reg]=y[n].to_numpy()
   if pref+'_'+reg in t:assert np.allclose(t[pref+'_'+reg],y[n])
 assert np.allclose(s.neu_MTG,t.neun,atol=1e-10)
 for reg,n in [('HIP','Hippocampus'),('MTG','Middle Temporal Cortex'),('STG','Superior Temporal Cortex'),('ERC','Entorhinal Cortex'),('V1','Pericalcarine Cortex'),('CTX','Hemisphere Cortex'),('WM','Hemisphere Cortical White Matter')]:
  left=m['Left '+n+' Volume'].apply(pd.to_numeric,errors='coerce')
  right=m['Right '+n+' Volume'].apply(pd.to_numeric,errors='coerce')
  assert not (left.notna()&right.notna()).any()
  if reg=='HIP':
   s['der']=np.where(left.notna(),0,np.where(right.notna(),1,np.nan))
  assert (left.notna().to_numpy()==(s.der==0)).all() and (right.notna().to_numpy()==(s.der==1)).all()
  s['vol_'+reg]=left.fillna(right).to_numpy()
 s=s[s.act==1].copy()
 for r in ['HIP','MTG','STG','DFC']:assert s['neu_'+r].min()>0 and s['neu_'+r].count()==len(s)
 print('N y cobertura',len(s),s.vol_HIP.count(),s.sa.sum(),s.dropna(subset=['vol_HIP']).sa.sum())
 print(s.filter(regex='^vol_|^neu_|^masa|^der$').count().to_dict())
 print(s[['vol_HIP','vol_MTG','vol_CTX','vol_WM','masa']].quantile([0,.5,1]).round(2).to_string())
 print(s.groupby(['sa','der'],dropna=False).size().to_dict())
 s.to_csv(d/'personas.csv',index=False)
 old=pd.read_csv(w/'resultados/parejas.csv',sep=';',decimal=',')
 old[['par','id_a','id_b','distancia']].to_csv(d/'parejas_previas.csv',index=False)
 v=pd.read_csv(w/'entrada/visitas.csv');v.to_csv(d/'visitas.csv',index=False)
if __name__=='__main__':main()
