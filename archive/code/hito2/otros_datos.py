from pathlib import Path
import numpy as np,pandas as pd,sys
b=Path(__file__).resolve().parent
w=Path(sys.argv[1]) if len(sys.argv)>1 else b.parent/'hito'
raw=Path(sys.argv[2]) if len(sys.argv)>2 else b
d=b/'entrada'
def extra():
 dd=pd.read_excel(w/'donors.xlsx').set_index('Donor ID').sort_index()
 m=pd.read_excel(raw/'mri.xlsx').set_index('Donor ID').loc[dd.index]
 q=pd.read_excel(w/'qPath.xlsx',sheet_name='Travaglini 2026 (multi-region)')
 c=pd.read_excel(w/'cog.xlsx')
 df=dd[dd['Primary Study Name']!='ACT']
 assert len(df)==15 and len(set(df.index)&set(c.loc[c.study=='ACT','Donor ID']))==0
 y=q[q['brain region']=='MTG'].set_index('Donor ID').loc[df.index]
 vol=m['Left Entorhinal Cortex Volume'].fillna(m['Right Entorhinal Cortex Volume']).loc[df.index]
 rows=[]
 for j,don in enumerate(df.index):
  vals=c.loc[c['Donor ID']==don,['age_vis','MEM_E']].dropna()
  if len(vals)>=3 and vals.age_vis.nunique()>=3:
   r=np.polyfit(vals.age_vis-vals.age_vis.min(),vals.MEM_E,1)[0]
  else:r=np.nan
  rows.append(dict(codigo='R'+str(j+1),area_MTG=y.loc[don,'percent NeuN positive area'],vol_ERC=vol.loc[don],sin_demencia=int(df.loc[don,'Cognitive Status']=='No dementia'),memoria_cruda=r,n_medidas=len(vals)))
 t=pd.DataFrame(rows)
 for r in ['DFC','MTG','STG','HIP']:
  t['tau_'+r]=q[q['brain region']==r].set_index('Donor ID').loc[df.index,'percent AT8 positive area'].to_numpy()
 assert len(t)==15 and t.memoria_cruda.notna().sum()==11
 t.to_csv(d/'otros_donantes.csv',index=False)
if __name__=='__main__':extra()
