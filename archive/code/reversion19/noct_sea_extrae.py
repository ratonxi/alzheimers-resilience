from sea_mito import *
import sea_mito_extrae as sm
DEFENSE={
 'sintesis':'GCLC GCLM GSS','reciclaje':'GSR','importacion':'SLC25A39','transporte':'SLC25A39 SLC25A40',
 'transulfuracion':'CBS CTH','sustratos':'SLC7A11 SLC1A1 SLC3A2 SLC1A4 SLC1A5',
 'oxidantes':'NQO1 HMOX1 NFE2L2 TXNRD1 GSTA4 GSTM3 GSTP1','degrada':'CHAC1 CHAC2 GGT1',
 'NADPH_mt':'NNT IDH2 ME3 MTHFD2L','NADPH_cito':'ME1 IDH1 G6PD PGD MTHFD1',
 'defensa_mt':'TXNRD2 PRDX3 GSR GLRX2 SOD2',
 'mtFAS':'MCAT OXSM MECR CBR4 HSD17B8 HTD2 NDUFAB1','liposintesis':'LIAS LIPT1 LIPT2',
 'lipoyl':'DLAT DLST DBT GCSH','reloj':'ARNTL CLOCK NPAS2 PER1 PER2 PER3 CRY1 CRY2 NR1D1 NR1D2 DBP TEF',
 'mito_5':'BCKDHB BDH1 DBT MRPL47 FASN',
 'pre':'SYT1 SYN1 SYN2 SYP STXBP1 SNAP25','post':'DLG4 SYNGAP1 CAMK2A GRIA1 GRIA2 GRIN1 HOMER1',
 'actividad':'ARC EGR1 FOS NPAS4','identidad':'NEFH NEFL RBFOX3 MAP2',
 'estrategia':'NOCT MACROD1 NADK NADK2 AFG3L2 GPX1 GPX4 KEAP1 NRF1 NQO2 GGT5 GSR SLC25A39',
 'otras':'VGF NRN1 NPTX2 GSTM1 GSTM2 GSTM3 GSTM4 GSTM5 GSTO1 GSTO2 MT1X MT2A CTH SHMT1 SHMT2 NAMPT NMNAT2 SARM1 CARS2 AIFM2 AIFM1 FDX1 FDX2 ALDH1L1 GLUL SAT1 SRM ODC1 AMD1 MAT2A AHCY MTR MTHFR GATM BHMT GLS GLS2 GLS1 GAD1 GAD2 SLC6A11 GRHPR NDUFS8 SCG2 FASN RIMS1 DNM1 ATP8A1 WWC1 PLD3 TMEM30A'}
DG={k:v.split() for k,v in DEFENSE.items()}
NAMES=sorted(set(' '.join(DEFENSE.values()).split()))
def newpath(stem):return C/f'NOCT_SEA_{stem}.npz'
def loadnoct(cl):
 with np.load(newpath(cl),allow_pickle=False) as t:
  assert DESC.loc['pseudobulk/'+cl+'.h5ad'].sha256==t['source'].item()
  v=idxblock(cl);m=pd.DataFrame(t['m'],columns=t['labs'])
  for i,s in enumerate(QS):v[s]=t['qc'][:,i]
  assert v.index.equals(m.index) and np.array_equal(t['tot'],v.suma_X)
 return v,m
def run():
 sm.where=newpath
 sm.ADDED=list(dict.fromkeys(sm.ADDED+NAMES))
 sm.maplabels.cache_clear()
 g,ix,names,info=sm.maplabels();save(info[info.gen.isin(NAMES)],'noct_sea_map')
 print('ausentes',set(NAMES)-set(names),flush=True)
 reg=[]
 for cl in STEMS:
  rec=sm.extract(cl);reg.append(rec)
  v,x=loadnoct(cl)
  with np.load(where(cl),allow_pickle=False) as old:
   assert np.array_equal(old['m'],x[old['labs']].values)
  print(cl,rec['filas'],rec['genes'],flush=True)
 save(reg,'noct_sea_lee')
if __name__=='__main__':run()
