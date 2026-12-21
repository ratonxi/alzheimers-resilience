from r6_ceros import *
import hashlib
def run():
 p=C/'ovillos_aislado';r=p/'recalculo'
 for name in ['auditar_ovillos.py','signos_exactos.py','r6_17181.tsv']:
  assert digest(p/name)==digest((R if name.endswith('.tsv')else D)/name)
 f=tab('ovillos_sin_modelo',r).set_index('gen')
 h=tab('ovillos_resumen',r)
 print(h.to_string(index=False),flush=True)
 idx,modes,opts=prepare()
 x,raw=process(idx,modes)
 uu=tab('r6_ceros_exacto');uu=uu[uu.umbral==58].set_index('metodo')
 baseline=('qc_-1','cuantil','mediana')
 proofs=[]
 for method in h.analisis:
  d=np.vstack([x[s,k,method]for s,k in zip(LOCI,baseline)])
  a=f.loc[idx]
  assert np.array_equal(a[method+'_mas'],(d>1.e-10).sum(axis=0))and np.array_equal(a[method+'_menos'],(d< -1.e-10).sum(axis=0))
  panel=h[h.analisis.eq(method)].iloc[0]
  assert np.isclose(panel.p_global,uu.at[method,'p_sin_modelo'],rtol=1.e-7,atol=1.e-14)
  for s,k in zip(LOCI,baseline):
   w=x[s,k,'empate']
   v=(raw[s,k][0]+raw[s,k][1]>0).sum(axis=0)if s!='EC'else np.full(len(idx),10)
   pct=np.exp2(np.divide(w.sum(axis=0),v,where=v!=0,out=np.full(len(idx),np.nan)))
   assert np.allclose((pct-1.)*100,a[s+'_pct'],equal_nan=True,rtol=1.e-7,atol=1.e-8)
  proofs.append(dict(metodo=method,genes=len(idx),signos_iguales=len(idx),p_exacta=uu.at[method,'p_sin_modelo']))
 # No transferir ningún archivo de muestras. Las dos salidas son exclusivamente resúmenes por gen.
 save(pd.DataFrame(proofs),'r6_contraste_aislado')
 for name in ['ovillos_sin_modelo.tsv','ovillos_resumen.tsv']:
  (R/name).write_bytes((r/name).read_bytes())
 print('Comprobadas',len(f)*3,'filas de comparaciones de signos y tres cálculos simultáneos.',flush=True)
if __name__=='__main__':run()
