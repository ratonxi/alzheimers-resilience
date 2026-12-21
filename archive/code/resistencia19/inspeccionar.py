from comun import *
import io
sys.path.append(str(D.parent/'plataforma19'))
from espacio import Parcial
for key in sys.argv[1:]:
 dest=DATA/files[key]
 r=dest if dest.exists() else Parcial(M[key])
 with h5py.File(r,'r') as h:
  show_h5(h)
  print('obsid',h['obs'].attrs.get('_index'),h['obs'][h['obs'].attrs.get('_index')][:3])
  print('varid',h['var'].attrs.get('_index'),h['var'][h['var'].attrs.get('_index')][:3])
  for k in ['X']+['layers/'+z for z in h['layers'].keys()]:
   t=h[k]; print(k,dict(t.attrs),[(v,t[v].shape,t[v].dtype,t[v].chunks) for v in ['indptr','data','indices']] if 'data' in t else 'dense')
   if 'data' in t:print(t['data'][:12])
