from r6_pan_sea_lee import *
from r6_pan_completo import source_all,load_all
def precache():
 sm.where=stagepth3;genes=panel()
 sm.ADDED=list(dict.fromkeys(sm.ADDED+NAMES+GENES+NPGEN+genes))
 sm.maplabels.cache_clear()
 for cl in ['Sncg','Pax6']:
  sm.extract(cl);source_all(cl)
  print(cl,[(k,len(q))for k,(q,x)in load_all(cl).items()if k[0]=='MTG'],flush=True)
if __name__=='__main__':precache()
