from r6_pan import *
def main():
 t=tab('r6_pan_cuatro')
 genes=sorted(set(t[t.q.le(.05)|t.q_global.le(.05)].gen)|set(NPGEN)|set('SYTL2 SHC3 TANC1 LGI2 ADCY2 LRP8 NRXN3 SLC25A29 KCNJ3 GABBR1 GABBR2 FAM171B NLRP3'.split()))
 out=[];single=[]
 for j in ['principal','mil','segura','SFG','completo','autor','sin_ajuste']:
  for cl in LEX:
   if j=='completo' and cl in ['Sst','Pvalb','L23-IT']:continue
   z=wide(SERIES,cl,j,genes)
   single.extend([u[0].reset_index(names='gen').assign(clase=cl,serie=h,modelo=j)for h,u in z.items()])
   for m,hs in [('cuatro',SERIES[1:]),('cinco',SERIES),('sin_somas',[h for h in SERIES if h!='GSE129308']),('sin_somas_ext',[h for h in SERIES[1:]if h!='GSE129308']),('sin_EC',[h for h in SERIES if h!='GSE147528']),('sin_EC_ext',SERIES[2:])]:
    b=[k for k in hs if k in z]
    if len(b)<3:continue
    if j=='autor' and A46 not in hs:continue
    if j=='SFG' and SERIES[1]not in hs:continue
    q=meta(z,b)
    out.append(q.reset_index(names='gen').assign(clase=cl,modelo=j,grupo=m,series='|'.join(b)))
  print(j,flush=True)
 a=pd.concat(out,ignore_index=True);u=pd.concat(single,ignore_index=True)
 v=a[(a.grupo=='cuatro')&a.modelo.eq('principal')].merge(t,on=['clase','gen'])
 assert np.allclose(v.z_x,v.z_y,atol=1.e-9)
 save(a,'r6_pan_var');save(u,'r6_pan_var_series')
 print(report(a[(a.clase=='L23-IT')&(a.gen=='SYTL2')&a.grupo.isin(['cuatro','cinco','sin_somas_ext'])],'modelo grupo k n neg z p p_peor',6),flush=True)
if __name__=='__main__':main()
