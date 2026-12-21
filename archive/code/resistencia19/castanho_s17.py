from chicago_castanho import *
def gen():
 annot=rb(15);annot=annot[annot.D.str.contains(r'\bSST\b')]
 prop=rb(18);a=[]
 for p in annot.itertuples():
  sub=prop[{'DLPFC':['B','C','D','E'],'EC':['G','H','I','J'],'HC':['L','M','N','O']}[p.A]].copy()
  hit=sub[sub.iloc[:,0]==p.C];assert len(hit)==1
  a.append([p.A,p.C,p.D,*[float(val) for val in hit.iloc[0,1:].tolist()]])
 z=pd.DataFrame(a,columns=['region','subtipo','etiqueta','res_ctrl','ad_ctrl','ad_res'])
 save(z,'castanho_proporcion');print(z.to_string(index=False),flush=True)
 f=rb(20);f=f.iloc[2:].copy().fillna('')
 f['grupo']=f.A.replace('',np.nan).ffill()
 f=f[(f.D=='SST')&f.E.isin(['SSTR2','SSTR1'])].copy()
 f.F=pd.to_numeric(f.F);f.G=pd.to_numeric(f.G)
 print('filas',len(f),f.grupo.value_counts().to_dict(),f.G.max())
 print(f.groupby(['grupo','E']).size())
 q=f.groupby(['grupo','B','E']).agg(pares=('C','size'),distintos=('C','nunique'),f_media=('F','mean'),total=('F','sum'),pmax=('G','max')).reset_index()
 q.columns=['grupo','emisor','receptor','pares','destinos','media_peso','suma_peso','max_p']
 save(q,'castanho_cellchat');print(q.round(5).to_string(index=False))
 b=rb(2);print(b[b.F.isin(['SST','SSTR1','SSTR2','KIF26B','RBFOX1','MEF2C','GAD1','GAD2','PVALB','VIP'])].iloc[:,:6].to_string(index=False))
 u=rb(12).iloc[2:5,:].copy();u.columns=['region','controles','ad','resilientes','total'];save(u,'castanho_tamanos')
if __name__=='__main__':gen()
