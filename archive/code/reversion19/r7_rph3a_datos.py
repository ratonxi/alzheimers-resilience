"""Revisión independiente de señal de fusión en el conjunto abierto 10.34894/CHFSZX. Solo estadísticas."""
from pathlib import Path
import numpy as np,pandas as pd,itertools
from scipy import stats
def readfiles(src):
 data={}
 for k in ['3','s2','5']:
  d=pd.read_excel(src/f'R7_DataverseNL_fig_{k}.xlsx',sheet_name=None,engine='calamine',header=None)
  data.update({q.replace('Figure ',''):v for q,v in d.items()})
 return data
def measures(src):
 d=readfiles(src)
 def mat(q):
  t=d[q].iloc[2:,-3:].astype(float)
  assert d[q].iloc[1,-3:].to_list()==['WT','KO','KO + RPH3A']
  t.columns=['WT','KO','reexpresion']
  return t.reset_index(drop=True)
 def group(q):
  return d[q].iloc[2:,0].ffill().reset_index(drop=True)
 x,y,z=map(mat,['3G','3H','S2C'])
 a,b,c=map(mat,['3J','3K','S2G'])
 l,h=mat('S2A'),mat('2SB')
 assert np.allclose(l+h,x,rtol=0,atol=0,equal_nan=True)
 assert np.allclose(x/z,y,atol=1.e-6,rtol=0,equal_nan=True)
 assert np.allclose(a/c,b/100,atol=1.e-9,rtol=0,equal_nan=True)
 assert group('3J').equals(group('3K'))and group('3J').equals(group('S2G'))
 L=d['5B'].iloc[3:,:];g=L.iloc[:,0].ffill().reset_index(drop=True)
 def morph(t):
  y=t.astype(float).copy().reset_index(drop=True);y.columns=['WT','KO']
  return y
 def sheet(name):return morph(d[name].iloc[2:])
 raw=morph(L.iloc[:,7:9])
 div=morph(L.iloc[:,1:3])
 assert np.nanmax(abs((raw.div(raw.WT.groupby(g).transform('mean'),axis=0)-div).to_numpy()))<.001
 yield '3G','partida','fusiones',x,None
 yield '3H','partida','fusiones_por_reserva',100*y,None
 yield 'S2C','partida','reserva',z,None
 yield 'S2A','partida','serie_inicial',l,None
 yield 'S2B','partida','serie_final',h,None
 yield 'S2A+B','partida','porcentaje_en_segunda',100*h/x,None
 yield '3J','seguida','fusiones',a,group('3J')
 yield '3K','seguida','fusiones_por_reserva',b,group('3J')
 yield 'S2G','seguida','reserva',c,group('3J')
 yield '5B','morfologia','longitud_relativa',div,g
 yield '5B','morfologia','longitud_cruda',raw,g
 for key,m0 in zip(['5C','5D','5E'],['gránulos','densidad_gránulos','intensidad']):yield key,'morfologia',m0,sheet(key),None
def analyze(src,folder):
 summary=[];contr=[];sensitivity=[];batches=[];pair=[]
 for fig,mode,label,w,k in measures(src):
  info=dict(figura=fig,estimulo=mode,medida=label)
  for col in w:
   z=w[col].dropna()
   summary.append(dict(**info,grupo=col,n=len(z),tandas=k.nunique()if k is not None else np.nan,media=z.mean(),mediana=z.median(),minimo=z.min(),maximo=z.max(),p25=z.quantile(.25),p75=z.quantile(.75),cero=int((z==0).sum())))
  for c0,c1 in [('WT','KO'),('KO','reexpresion'),('WT','reexpresion')]:
   if c1 not in w:continue
   v=w[c0].dropna().to_numpy();b=w[c1].dropna().to_numpy()
   idp=dict(**info,desde=c0,hasta=c1)
   dif=b[:,None]-v[None,:]
   u,p=stats.mannwhitneyu(b,v,method='asymptotic')
   ma,mb=v.mean(),b.mean()
   t1=(b.sum()-b)/(len(b)-1)/ma;t0=mb/((v.sum()-v)/(len(v)-1))
   pair.append(dict(**idp,n0=len(v),n1=len(b),delta_media=mb-ma,cociente_media=mb/ma,cociente_mediana=np.median(b)/np.median(v),diferencia_pseudomediana=np.median(dif),probabilidad=u/dif.size,p_por_celula=p,cociente_min_sin_una=min(t1.min(),t0.min()),cociente_max_sin_una=max(t1.max(),t0.max())))
   if k is None:continue
   assert not k.isna().any()
   ww=w[[c0,c1]].groupby(k)
   for method,y in [('media',ww.mean()),('mediana',ww.median())]:
    assert y.notna().all().all()
    n=ww.count();delta=y[c1]-y[c0]
    for ky in y.index:batches.append(dict(**idp,metodo=method,semana=ky,n0=n.loc[ky,c0],n1=n.loc[ky,c1],a=y.loc[ky,c0],b=y.loc[ky,c1],delta=delta.loc[ky]))
    a0=delta.mean();v=delta.values
    exact=np.array(list(itertools.product([-1,1],repeat=len(v))))@v/len(v)
    p=(abs(exact)>=abs(a0)-1.e-10).mean()
    loo=(v.sum()-v)/(len(v)-1)
    sensitivity.append(dict(**idp,metodo=method,n=len(y),delta=a0,cociente=y[c1].mean()/y[c0].mean(),sube=(delta>0).sum(),baja=(delta<0).sum(),minimo_sin_una=loo.min(),maximo_sin_una=loo.max(),p_cambio_signos=p))
 # Cuánto de cada serie es aportado por la segunda, relativo al total de eventos.
 d=readfiles(src)
 for ix,col in enumerate(['WT','KO','reexpresion']):
  h=d['2SB'].iloc[2:,ix].dropna().astype(float)
  x=d['3G'].iloc[2:,ix].dropna().astype(float)
  contr.append(dict(grupo=col,n=len(x),total=x.sum(),primera=x.sum()-h.sum(),segunda=h.sum(),porcentaje=100*h.sum()/x.sum()))
 for key,r in [('resumen',summary),('comparaciones',pair),('semanas',batches),('sensibilidad',sensitivity),('series',contr)]:
  pd.DataFrame(r).to_csv(folder/('r7_rph3a_'+key+'.tsv'),sep='\t',index=False,float_format='%.12g',lineterminator='\n')
if __name__=='__main__':analyze(Path('fuentes'),Path('res'))
