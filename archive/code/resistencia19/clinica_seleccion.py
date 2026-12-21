from clinica_chicago import *
def main():
 t,F,X,g=clinical()
 out=[]
 for label,d in list(systems(t))+[(str(k),v) for k,v in t.groupby('grupo')]:
  nm,s,c=next(configs(d))
  for adj,C in [('grupo',pd.get_dummies(s.grupo,dtype=float,drop_first=True)),('grupo_aj',pd.concat([c,pd.get_dummies(s.grupo,drop_first=True,dtype=float)],axis=1))]:
   for k in ['VGF','SST14','promedio','promedio_cond','promedio_rel','graninas','NAPP19','TAC1_rel']:
    if k=='promedio_cond':x=s.promedio;Z=C.assign(graninas=s.graninas)
    elif k=='promedio_rel':x=zscore(((t.VGF+t.SST14)/2-t.graninas).to_numpy())[s.index];Z=C
    elif k=='TAC1_rel':x=zscore((F.TAC1-t.graninas).to_numpy())[s.index];Z=C
    else:x=s[k];Z=C
    if len(Z)-np.linalg.matrix_rank(design(Z))<7:continue
    out.append([label,adj,k,*linear(x,s.cogn_global_lv,Z)])
 a=pd.DataFrame(out,columns=['muestra','ajuste','senal']+fields);a['q']=bh(a.p_hc3)
 save(a,'clinica_interna')
 print(a.query("ajuste=='grupo_aj' and senal in ['promedio','promedio_cond']").round(5).to_string(index=False),flush=True)
if __name__=='__main__':main()
