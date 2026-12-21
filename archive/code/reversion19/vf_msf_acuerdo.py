"""Comprobación de las posiciones del plan contra las seis cuantificaciones MSF.
Nunca reasigna una columna a otra persona. No se inspeccionan los grupos clínicos en la comprobación."""
from vf_msf_resumir import *
def check(src,root,out):
 m,x,f,v,n,r,t,rep=all_lots(src,root,out,lots=range(1,7),solo_msfs=True)
 U=m.canal0
 sets=[np.array([np.flatnonzero(U==f'TMT{k:02d}_{h}').item()for h in CHANNELS[:-1]])for k in range(1,7)]
 assert len(np.unique(np.concatenate(sets)))==102
 avoid='VGF CCK CHGA CHGB SCG2 SCG3 APP SST RPH3A'.split()
 rows=[]
 for a,pick in enumerate(sets):
  for key,sel in [('completa',f.n.eq(102)),('otras',~f.n.eq(102))]:
   q=sel&f.unica&~f.gen.isin(avoid)&v['base'].iloc[pick].notna().all()
   if not q.any():continue
   b=v['base'].loc[pick,q].to_numpy(copy=True)
   b-=b.mean(axis=0)
   for c,p in enumerate(sets):
    z=x.loc[p,q].to_numpy(copy=True)
    z-=z.mean(axis=0)
    cor=np.corrcoef(b,z)[:17,17:]
    diag=cor.diagonal()
    off=cor[~np.eye(17,dtype=bool)]
    won=(cor.argmax(axis=1)==np.arange(17)).sum()
    rows.append(dict(msf=a+1,hoja=c+1,seleccion=key,formas=int(q.sum()),mismas=won,esperada=diag.mean(),otras=off.mean(),q25=np.quantile(diag,.25),mediana=np.median(diag),q75=np.quantile(diag,.75),n=17))
 z=pd.DataFrame(rows)
 z['maximo']=z.groupby(['msf','seleccion']).esperada.transform('max')==z.esperada
 z['suficiente']=z.mismas.ge(16)&z.maximo&z.msf.eq(z.hoja)
 save0(z,out,'msf_alineacion')
 ok=z.loc[z.seleccion.eq('completa')&z.msf.eq(z.hoja),'suficiente'].sum()==6
 return (m,x,f,v,n,r,t,rep),z,ok
if __name__=='__main__':
 from origenes import C,F,A,R
 data,z,ok=check([F,A/'literatura'],C/'msf_21323',R)
 print(z[z.msf==z.hoja].round(4).to_string(index=False))
 print('Pasa control mínimo',ok)
 print(data[-2][['lote','candidato','misma_masa','base','referencia','completos']].to_string(index=False))
 print(data[-1].head().to_string(index=False))
