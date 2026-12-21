from r6_nppc_sea_lee import *
from r6_pan import OUT
EXTRA='''SLC25A29 SLC25A2 SLC25A15 SLC25A19 SLC25A13 SLC25A12 SLC25A22 SLC25A18 SLC25A32 SLC25A1 SLC25A11 SLC25A31
ARG1 ARG2 NOS1 NOS2 NOS3 ASS1 ASL OAT P4HA1 ODC1 OTC NOS1AP GATM BCKDHA GLS GLUD1 GAD1 GAD2 SLC1A1 SLC7A1
ADCY1 ADCY2 ADCY3 ADCY4 ADCY5 ADCY6 ADCY7 ADCY8 ADCY9 ADCY10 PDE4A PDE4B PDE4C PDE4D PDE7B PDE7A PDE2A 
GNAS RGS7 GNB1 GNAI1 GNAI2 GNAI3 PRKACA PRKACB PRKAR1A PRKAR2B CREB1 CREB3 CREBBP SHC1 SHC2 SHC3 SHC4 GRB2 SHC1 SOS1 MAPK1 MAPK3 NTRK1 NTRK2 NTRK3
LGI1 LGI2 LGI3 LGI4 ADAM22 ADAM23 ADAM11 CNTNAP2 CASPR2 KCNJ3 KCNJ6 KCNJ9 GABBR1 GABBR2
FAM171A1 FAM171A2 FAM171B LRP8 RELN NRXN3 NRXN2 NRXN1 SYT1 SYTL2 TANC1 LPL LAMP5 RBFOX2 RBFOX3
CAMK2A RYR2 GRM1 STXBP1 AC016831.7 NAA30 LINC01343 EIF1AX ZNF304 SYNPO CDH13 GLOD4 RAB3A'''.split()
def panel():
 p=tab('r6_pan_cuatro')
 q=tab('r6_pan_cinco')
 return sorted(set(p[p.q_global.le(.05)|p.q.le(.05)].gen)|set(q[q.q_global.le(.05)|q.q.le(.05)].gen)|set(EXTRA)|set(NPGEN))
def stagepth3(stem):return OUT/('SEA_'+stem+'.npz')
def get3(cl):
 with np.load(stagepth3(cl),allow_pickle=False) as t:
  assert DESC.loc['pseudobulk/'+cl+'.h5ad'].sha256==t['source'].item()
  v=idxblock(cl);m=pd.DataFrame(t['m'],columns=t['labs'])
  for i,s in enumerate(QS):v[s]=t['qc'][:,i]
  assert v.index.equals(m.index) and np.array_equal(t['tot'],v.suma_X)
 return v,m
def run():
 sm.where=stagepth3;genes=panel()
 sm.ADDED=list(dict.fromkeys(sm.ADDED+NAMES+GENES+NPGEN+genes))
 sm.maplabels.cache_clear()
 g,ix,names,info=sm.maplabels();save(info[info.gen.isin(genes)],'r6_pan_mapa')
 print(len(genes),len(set(genes)-set(names)),flush=True)
 reg=[];keys=['Sst','Pvalb','L23-IT']+[i for i in STEMS if i not in ['Pvalb','Sst','L23-IT']]
 for cl in keys:
  rec=sm.extract(cl);reg.append(rec);v,x=get3(cl)
  with np.load(stagepth2(cl),allow_pickle=False) as prior:
   old=pd.Index(prior['labs']);valid=old.isin(x.columns)
   assert set(old[~valid])==set('ALKAL2 GADL1 SLC6A3 THSD7A DDC RBP4 SLC18A2 WT1 PTHLH GCH1 INF2 CPLX3 PSMC3IP CRHR1 RGS9 PCP4 CFAP47 GABRQ'.split())
   assert np.array_equal(prior['m'][:,valid],x[old[valid]].to_numpy())
  print(cl,rec['filas'],rec['genes'],flush=True)
 save(reg,'r6_pan_lee')
if __name__=='__main__':run()
