from r6_multi import *
from r6_somas_lee import getarr,mapper,predict,NUEVO
from r6_nuevas_lee import panel,models
SEEDS='CAP2 FBXW7 DDIT3 RSRP1 LONP1'.split()
EXTRA='CFL1 CFL2 ACTB ACTG1 GAP43 STMN2 MAP1B NRXN3 NRXN2 NRXN1 AIF1 SPI1 C1QA C1QB C1QC P2RY12 CSF1R CX3CR1 CD68 TMEM119 TYROBP C3 GFAP AQP4 ALDH1L1 SLC1A2 SLC1A3 MBP MOG CLDN5 DDIT4 ATF4 ATF5 ATF3 HSPA5 HSPA9 HSPD1 CLPP ASNS TRIB3 PPP1R15A CHAC1 HMOX1 NQO1 XBP1 DNAJB9 HERPUD1 FOSB JUNB EGR4 DDN TBCB RMDN2 ADARB1 HES4 RPH3A MID1IP1 SHANK3 SLC17A7 CAMK2A SLC17A6 GAD2 PVALB VIP RBFOX3 NEFL NEFM SCG2 SCG3 PCSK2 PCSK1N NPTX2 NPTXR SYP STXBP1 SYN1 SNAP25 MAPT APP TSPO NRGN BDNF RELN SATB1 SATB2 NPY HTR3A MEF2C GABRA1 GABRB2 GABRG2 GPHN LHX6 SLC6A1 COL5A2 MIAT THY1 GPX3 APLP2 RTCB FLRT1 RPRML RPS6KA5 PARM1 COX6A1 LAMP5'.split()
USED=list(dict.fromkeys(SEEDS+GEN+GEN2+EXTRA))
PATH=K/'puente_rna_sst.parquet'
def getrna():
 if PATH.exists():return pd.read_parquet(PATH)
 d=rna()
 with h5py.File(next(OLD.glob('SEAAD_Sst_*RNA*.h5ad')),'r')as h:
  w=pd.Index(h['var/index'].asstr()[:]); assert w.is_unique
  assert np.array_equal(d.key.to_numpy(),field(h,'sample_id'))
  cols=w.intersection(USED)
  assert set(SEEDS+GEN)<=set(cols)
  lut=np.full(len(w),-1,dtype=np.int32);lut[w.get_indexer(cols)]=np.arange(len(cols))
  a=h['layers/UMIs'];p=a['indptr'][:]
  assert len(d)+1==len(p)
  result=np.zeros((len(d),len(cols)),np.int32)
  nn=[]
  for j in range(0,len(d),3500):
   k=min(len(d),j+3500)
   ix=lut[a['indices'][p[j]:p[k]]]
   ok=np.flatnonzero(ix>=0)
   rows=j+np.searchsorted(p[j:k+1]-p[j],ok,side='right')-1
   x=a['data'][p[j]:p[k]]
   assert np.all(x==x.astype(np.int32))
   np.add.at(result,(rows,ix[ok]),x[ok].astype(np.int32))
   nn.extend(np.add.reduceat(x,p[j:k]-p[j],dtype=np.float64))
  assert np.array_equal(np.array(nn),d.n)
  v=pd.DataFrame(result,columns=cols)
  check=cols.intersection(d.columns)
  assert np.array_equal(d[check].values,v[check].values)
  print('SST SEA',len(v),len(cols),'verificados',len(check),flush=True)
  v['key']=d.key;v.to_parquet(PATH)
 return v
def frontal():
 p=NUEVO/'puente_rna.parquet'
 t=pd.read_parquet(NUEVO/'retag.parquet')
 if p.exists():return t.join(pd.read_parquet(p))
 d,g,x=getarr()
 assert d.equals(t[d.columns])
 ok0=g.simbolo.isin(USED)&~g.simbolo.duplicated(keep=False)
 nc=g.simbolo[ok0]
 y=pd.DataFrame(x[:,ok0.to_numpy()].toarray(),columns=nc.to_numpy())
 assert set(SEEDS+GEN)<=set(y)
 v=pd.read_parquet(NUEVO/'expr_sel.parquet')
 ck=v.columns.intersection(y.columns)
 assert np.array_equal(v[ck],y[ck])
 mp=mapper(g)
 sub=mp.copy().tolil();ix=np.flatnonzero(g.simbolo.isin(SEEDS));sub[ix,:]=0
 sub=sub.tocsr();sub.eliminate_zeros()
 pred,pr,hit=predict(x,sub,t.qc.to_numpy())
 y['cl_hide']=pred;y['si_hide']=t.qc&hit
 print('frontal',y.shape,len(ck),int((t.qc&(t.cl!=pred)).sum()),flush=True)
 ann=panel();info=[]
 for gene in SEEDS+['NRXN3','VGF','SST','GAD2']:
  info.append(dict(gen=gene,n_modelos=sum(gene in set(ann.simbolo.iloc[m['sel']])for m in models()),etiquetas_cambian_al_quitar_cinco=int((t.qc&(t.cl!=pred)).sum()),clasificadas=int(t.qc.sum())))
 save(pd.DataFrame(info),'r6_puente_variables')
 y.to_parquet(p)
 return t.join(y)
if __name__=='__main__':frontal();getrna()
