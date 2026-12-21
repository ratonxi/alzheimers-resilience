from sea_extrae import *
from vgf_funcion import TARGETS
def desired():
 prot=pd.read_parquet(C/'pares0_banner_a.parquet').gen
 itg=tab('itg_elige').gen
 fixed='''TRAPPC3 PAFAH1B3 PAFAH1B2 PAFAH1B1 CLIP2 ADAMTS2 ARRDC2 HMGN2 DYNC1H1 DCTN1 NDEL1 NDE1 KIF5A KIF1A TRAPPC1 TRAPPC2 TRAPPC4 TRAPPC5 TRAPPC6A TRAPPC6B TRAPPC9 TRAPPC10 TRAPPC11 TRAPPC12 TRAPPC13 DBT BCKDHB BCKDHA DLD BCKDK PPM1K PDK1 PDK2 PDK3 PDK4 PPM1A MPC1 MPC2 PDHA1 PDHB DLAT PDHX PDP1 PDP2 OGDH DLST DHTKD1 GCSH LIAS LIPT1 LIPT2 FDX1 FDX2 GCSH BOLA3 ISCA1 IBA57 SLC25A1 ACACA MECR GPX4 PCSK1N PBXIP1 GABBR1 GABBR2 PLCL2 UBA1 ATAD1 TXNRD1 ABCA1 TMEM30A ATP8A1 CLCN3 RPS6KA2 RPS6KA1 RPS6KA3 GRM3 KIAA1045 PHF24 PAFAH2 PLA2G7 PTAFR NRN1 VGF NPTX1 NPTX2 NPTXR CHGA CHGB SCG2 SCG3 PCSK2 SCG5 PTPRN PTPRN2 SORCS1 SORCS2 SORCS3 BDNF NTRK2 RELN LRP8 SORT1 CPE GPC1 GRIA1 GRIA2 GRIA3 GRIA4 CAMK2A GRIN1 MAP2 TUBB3 SNAP25 SYN1 SYN2 STXBP1 SYT1 SLC17A7 RBFOX3 SLC32A1 GAD1 GAD2 GADL1 TH AIF1 GJA1 SLC1A3 GFAP ALDH1L1 TREM2 C1QA MOBP RPLP0 PRNP SOX6 CUX2 CUX1 SATB2 RORB NRXN1 NLGN1 NLGN2 GATAD2A GRIP1 PRKCA DLG4 STX1A SEPTIN5 RPH3A DOC2B SYP SLC6A1 APP GRN ADAM17 TACE PLD3 EEA1 RAB5A APOE ADAM10 TMEM97 PGRMC1 BACE1 MAPT ANK3 SARM1 NAMPT NMNAT2 ATP8A2'''.split()
 prior=set(tab('sea_panel').gen)
 z=set(fixed)|prior|set(prot.dropna().tolist())|set(TARGETS)|set(itg.dropna())
 return sorted(z),set(fixed)
def map_genes():
 g=genes();src,core=desired()
 # Use the exact SEA gene symbol; retain the archived protein symbol in coverage even when absent.
 assert np.array_equal(g.index,g.columna_0)
 valid=g.simbolo.notna()&~g.simbolo.duplicated(keep=False)&g.simbolo.isin(src)
 ix=g.index[valid].to_numpy(dtype=np.int64)
 names=g.simbolo.iloc[ix].to_numpy(dtype=str)
 hit=set(names)
 cv=[dict(gen=n,seleccion=int(n in core),medido=int(n in hit)) for n in src]
 save(cv,'sea_ampliado')
 print('n',len(names),'no encontrado de lista',sorted(core-hit),flush=True)
 return g,ix,names
def pull(file,g,ix,names):
 block=L.loc[L.archivo.eq(file)].sort_values('fila_0')
 path=sea_file('pseudobulk/'+file)
 cache=C/('ext_sea_'+path.stem+'.npz')
 src=DESC.loc['pseudobulk/'+file].sha256
 if cache.exists():
  with np.load(cache,allow_pickle=False) as t:
   valid=np.array_equal(t['labs'],names) and t['source'].item()==src and len(t['tot'])==len(block)
   if valid:return dict(archivo=file,filas=len(block),nucleos=block.n.sum(),genes=len(names),sha256=src,salida=digest(cache))
 with h5py.File(path) as f:
  assert np.array_equal(f['var/index'].asstr()[:],g.simbolo.to_numpy()),file
  assert np.array_equal(f['var/gene_ids'].asstr()[:],g.Ensembl.to_numpy()),file
  assert np.array_equal(block.fila_0,np.arange(len(block))) and f['X'].shape[0]==len(block)
  for key,col in [('Donor ID','Donor ID'),('Brain Region','Brain Region'),('Number of nuclei','n'),('method','method'),('experiment_component_failed','experiment_component_failed'),('Subclass','Subclass'),('sample_name','sample_name'),('Supertype','Supertype')]:
   assert np.array_equal(np.asarray(readcol(f['obs'],key)),block[col].to_numpy()),(file,col)
  m=np.empty((len(block),len(ix)),np.uint32)
  rows0=f['X'].chunks[0]
  by=rows0*max(1,270//rows0)
  for start in range(0,len(block),by):
   v=f['X'][start:start+by]
   t=v.astype(np.uint32)
   assert np.array_equal(t,v) and np.array_equal(t.sum(axis=1),block.suma_X.iloc[start:start+by].to_numpy())
   m[start:start+by]=t[:,ix]
  with np.load(B/'integrado/matrices'/(path.stem+'.npz')) as file0:
   z=file0['X'][:,ix]
  cmp=np.zeros(z.shape,np.int64)
  np.add.at(cmp,block.fila_npz_0.to_numpy(),m)
  assert np.array_equal(cmp,z)
  with np.load(C/('sea_'+path.stem+'.npz'),allow_pickle=False) as t:
   pos=pd.Index(names).get_indexer(t['labs'])
   assert (pos>=0).all() and np.array_equal(t['m'],m[:,pos])
  tmp=cache.with_suffix('.partial.npz')
  np.savez_compressed(tmp,labs=names,source=np.array(src),m=m,tot=block.suma_X.to_numpy(np.int64))
  tmp.replace(cache)
 return dict(archivo=file,filas=len(block),nucleos=block.n.sum(),genes=len(names),sha256=src,salida=digest(cache))
def run():
 g,ix,names=map_genes()
 progress=[]
 for file in tab('sea_integridad').archivo.to_list():
  rows=pull(file,g,ix,names)
  progress.append(rows)
  print(file,rows['filas'],flush=True)
 save(progress,'sea_ampliado_control')
if __name__=='__main__':run()
