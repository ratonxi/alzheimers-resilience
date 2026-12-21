from r6_cel_cruce import all0
from origenes import *
from pathlib import Path
import numpy as np
from kit_pares.materias_pares import prepare
from r6_puente_lee import frontal
if __name__=='__main__':
 idx,raw,ss,filt,qc=prepare([OLD/'cohortes/GSE129308',C/'contraste_publico',F],False,True)
 idx0,raw0,xx,ec=all0()
 j=idx.get_indexer(idx0)
 assert (j>=0).all()and len(idx0)==len(idx)
 for code,key in [('l23',('BA9','si_9')),('qc',('BA9','qc_-1')),('stg',('STG','mediana'))]:
  for i,(u,v)in enumerate(zip(raw[code],raw0[key])):
   t=u[:,j]if i<=1 else u
   assert np.allclose(t,v,atol=1.e-10,rtol=0.),(code,i,np.max(np.abs(t-v)))
  print(code,'ok',flush=True)
 for name,u in ss.items():
  delta=np.max(np.abs(u[:,j]-ec[name]))
  print(name,'delta',delta,flush=True)
  assert delta<1e-10
 d=frontal()
 hidden=d[d.grupo.isin(['AT8','MAP2']) & d.si_hide & d.cl_hide.eq(9)]
 z=hidden.groupby('grupo').size().sort_index()
 assert np.array_equal(qc[qc.clase=='oculta'].somas.to_numpy(),z.to_numpy())
 print('Comprobado',flush=True)
