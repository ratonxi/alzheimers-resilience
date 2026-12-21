from r6_sea_lee import *
from r6_nppc_lee import NP,NPGEN
def stagepth2(stem):return NP/('SEA_'+stem+'.npz')
def get2(cl):
 with np.load(stagepth2(cl),allow_pickle=False) as t:
  assert DESC.loc['pseudobulk/'+cl+'.h5ad'].sha256==t['source'].item()
  v=idxblock(cl);m=pd.DataFrame(t['m'],columns=t['labs'])
  for i,s in enumerate(QS):v[s]=t['qc'][:,i]
  assert v.index.equals(m.index) and np.array_equal(t['tot'],v.suma_X)
 return v,m
def run():
 sm.where=stagepth2
 sm.ADDED=list(dict.fromkeys(sm.ADDED+NAMES+NPGEN+'NPPC WT1 KDR RGS9 ALKAL2 CENPA PSMC3IP RBM45 INF2 CFAP47 SLC6A3 GCH1 DDC SLC18A2 TH RBP4 PAX6 GRIK1 KCNIP1 CALB1 PTHLH CPLX3 GAD1 GABRQ GAD2 CALB2 THSD7A SYT2 PVALB PCP4 SOX6 ADCYAP1 LPL LHX6 PDE10A NPR1 NPR2 NPR3 DKK3 GADL1 CRH CRHR1'.split()))
 sm.maplabels.cache_clear()
 g,ix,names,info=sm.maplabels();save(info[info.gen.isin(NPGEN)],'r6_np_mapa')
 print('ausentes',set(NPGEN)-set(names),flush=True)
 reg=[];keys=['Pvalb','Sst','L23-IT']+[i for i in STEMS if i not in ['Pvalb','Sst','L23-IT']]
 for cl in keys:
  rec=sm.extract(cl);reg.append(rec);v,x=get2(cl)
  with np.load(stagepth(cl),allow_pickle=False) as old:
   assert np.array_equal(old['m'],x[old['labs']].values)
  print(cl,rec['filas'],rec['genes'],flush=True)
 save(reg,'r6_np_lee')
if __name__=='__main__':run()
