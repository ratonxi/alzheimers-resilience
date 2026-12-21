from sea_extreg import *
from sea_extrae import genes as original_genes,extra
from hurst_recuperar import path_mito,complexes,ROMA
from sea_ampliar import desired
import json
ADDED=' '.join(['NPAS4 ARC FOS EGR1 FOSB JUNB BDNF EGR3 NPTX2 NRN1 VGF WWC1','BCL2L1 SARM1 NAMPT NMNAT2 ATF4 ATF5 DDIT3 PPP1R15A EIF2AK3 EIF2S1 EIF2B2 CREB1 RBFOX3 NEFH MAP2 NEFL SNAP25 SYP SYT1 SYN1 SYN2 STXBP1 DLG4 HOMER1','MIGA1 NOCT AFG1L ATP5MK FDX2 DMAC2L MAIP1 TIMM29 MRPL58 MMUT ATP5PF BCKDHB BDH1 DBT MRPL47 FASN PAFAH1B3 GRHPR GAD2 SLC17A7 GAD1','ENO1 ENO2 GAPDH LDHA LDHB HEXA ALDOA ALDOC PGK1 GPI PFKP HK1 HK2 TPI1 PGAM1 PGM1 PKM','SLC2A1 SLC2A3 SLC16A1 SLC16A3 SLC16A7 GLUL SOX10 SLC1A2 SLC1A3 GJA1 SLC6A11 MOG MBP PLP1 AIF1 ITGAM CD74 P2RY12 TYROBP GFAP TMEM119']).split()
@lru_cache(None)
def maplabels():
 g=original_genes()
 mt=path_mito()
 prior=set(desired()[0])
 assert g.Ensembl.is_unique and np.array_equal(g.index,g.columna_0)
 ens=pd.Series(g.index,index=g.Ensembl)
 sym=pd.Series(g.index,index=g.simbolo)
 sym=sym.loc[~sym.index.duplicated(keep=False)]
 q=[];pairs={}
 levels={k:v for v,gs in complexes().items() for k in gs}
 ids=mt.EnsemblGeneID_mapping_version_20200130
 avoid=set(ids[ids.duplicated(keep=False)].to_list())
 want=sorted(set(mt.index)|set(ADDED)|set(shortpanel)|set(extra()))
 for name in want:
  i=sym.get(name)
  eid=ids.get(name,'')
  j=ens.get(eid) if eid and eid not in avoid else None
  mode='discordante' if j is not None and i is not None and i!=j else 'ensembl' if j is not None else 'simbolo' if i is not None else 'no'
  used=None if mode=='discordante' else j if j is not None else i
  if used is not None:
   if used in pairs:mode='conflicto';used=None
   else:pairs[used]=name
  q.append(dict(gen=name,mito=name in mt.index,complejo=levels.get(name,''),ref=mode,ensembl_mito=eid,salvado=used is not None,
      simbolo_SEA=g.simbolo.iloc[used] if used is not None else '',id_ens=g.Ensembl.iloc[used] if used is not None else '',previo=bool(i is not None and name in prior),col=used))
 info=pd.DataFrame(q)
 ix=np.array(sorted(pairs),np.int64);labs=np.array([pairs[v] for v in ix],str)
 assert len(set(labs))==len(labs) and set(ADDED[:9])<=set(labs)
 return g,ix,labs,info
def where(stem):return C/f'MitoSEA_{stem}.npz'
def idxblock(stem):return L[L.archivo.eq(stem+'.h5ad')].sort_values('fila_0').reset_index(drop=True)
def extract(stem):
 g,ix,names,info=maplabels();block=idxblock(stem)
 file='pseudobulk/'+stem+'.h5ad'
 nm=where(stem);src=DESC.loc[file].sha256
 if nm.exists():
  with np.load(nm,allow_pickle=False) as t:
   assert np.array_equal(t['labs'],names) and t['source'].item()==src and np.array_equal(t['tot'],block.suma_X)
   return json.loads(t['record'].item())|dict(salida=digest(nm))
 path=sea_file(file)
 with h5py.File(path) as f:
  assert np.array_equal(f['var/index'].asstr()[:],g.simbolo.to_numpy()),stem
  assert np.array_equal(f['var/gene_ids'].asstr()[:],g.Ensembl.to_numpy()),stem
  assert np.array_equal(block.fila_0,np.arange(len(block))) and f['X'].shape[0]==len(block)
  for key,col in [('Donor ID','Donor ID'),('Brain Region','Brain Region'),('Number of nuclei','n'),('method','method'),('experiment_component_failed','experiment_component_failed'),('Subclass','Subclass'),('sample_name','sample_name'),('Supertype','Supertype')]:
   assert np.array_equal(np.asarray(readcol(f['obs'],key)),block[col].to_numpy()),(file,col)
  m=np.empty((len(block),len(ix)),np.uint32)
  rows=f['X'].chunks[0]
  by=rows*max(1,270//rows)
  for start in range(0,len(block),by):
   v=f['X'][start:start+by]
   t=v.astype(np.uint32)
   assert np.array_equal(t,v) and np.array_equal(t.sum(axis=1),block.suma_X.iloc[start:start+by].to_numpy())
   m[start:start+by]=t[:,ix]
  nqs=np.column_stack([pd.to_numeric(pd.Series(readcol(f['obs'],'GEX_'+col)),errors='coerce').to_numpy(float) for col in QS.values()])
 with np.load(B/'integrado/matrices'/(stem+'.npz')) as file0:
  z=file0['X'][:,ix]
 cmp=np.zeros(z.shape,np.int64)
 np.add.at(cmp,block.fila_npz_0.to_numpy(),m)
 assert np.array_equal(cmp,z)
 with np.load(C/('ext_sea_'+stem+'.npz'),allow_pickle=False) as t:
  old=pd.Index(t['labs'])
  orig=g.simbolo.iloc[ix].to_list();match=old.get_indexer(orig);select=match>=0
  assert np.array_equal(t['m'][:,match[select]],m[:,select])
 temp=nm.with_suffix('.partial.npz')
 rec=dict(clase=stem,genes=len(ix),previos_comprobados=int(select.sum()),nuevos=int((~select).sum()),filas=len(m),nucleos=int(block.n.sum()),suma=int(m.sum()),sha256=src)
 np.savez_compressed(temp,labs=names,source=np.array(src),m=m,tot=block.suma_X.to_numpy(np.int64),qc=nqs,record=np.array(json.dumps(rec)))
 temp.replace(nm)
 return rec|dict(salida=digest(nm))
def launch():
 g,ix,names,info=maplabels()
 save(info,'sea_mito_nombres')
 print('rescate',info.groupby(['mito','ref']).size().to_dict(),flush=True)
 reg=[];keys=list(STEMS)+[s.split('.')[0] for s in tab('sea_integridad').archivo if s.split('.')[0] not in STEMS]
 assert len(set(keys))==len(keys)==29
 for k in keys:
  row=extract(k);reg.append(row)
  print(k,row['filas'],row['previos_comprobados'],row['nuevos'],flush=True)
 save(reg,'sea_mito_lectura')
if __name__=='__main__':launch()
