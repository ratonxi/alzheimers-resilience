from noct_sea_extrae import *
from r6_geo_in import GENES,K
def stagepth(stem):return K/('S6_'+stem+'.npz')
def get(cl):
 with np.load(stagepth(cl),allow_pickle=False) as t:
  assert DESC.loc['pseudobulk/'+cl+'.h5ad'].sha256==t['source'].item()
  v=idxblock(cl);m=pd.DataFrame(t['m'],columns=t['labs'])
  for i,s in enumerate(QS):v[s]=t['qc'][:,i]
  assert v.index.equals(m.index) and np.array_equal(t['tot'],v.suma_X)
 return v,m
def run():
 sm.where=stagepth
 sm.ADDED=list(dict.fromkeys(sm.ADDED+NAMES+GENES))
 sm.maplabels.cache_clear()
 g,ix,names,info=sm.maplabels();save(info[info.gen.isin(GENES)],'r6_sea_mapa')
 print('ausentes',set(GENES)-set(names),flush=True)
 reg=[];keys=list(STEMS)
 for cl in keys:
  rec=sm.extract(cl);reg.append(rec);v,x=get(cl)
  with np.load(newpath(cl),allow_pickle=False) as old:
   assert np.array_equal(old['m'],x[old['labs']].values)
  print(cl,rec['filas'],rec['genes'],flush=True)
 save(reg,'r6_sea_lee')
if __name__=='__main__':run()
