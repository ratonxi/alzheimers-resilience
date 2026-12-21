from motores import *
from comun import P,B,L,ids,readcol
import h5py
from programas import PANEL
SEA=B/'sea'
DESC=read(SEA/'descargas.tsv').set_index('ruta')
def sea_file(rel):
 p=SEA/rel
 h=DESC.loc[rel]
 assert p.stat().st_size==h.bytes and digest(p)==h.sha256,p.name
 return p
def genes():
 a=read(B/'integrado/genes.tsv')
 assert np.array_equal(a.columna_0,np.arange(len(a))) and a.Ensembl.is_unique
 return a
def extra():
 panels=['GABRA1 GABRA2 GABRA3 GABRA4 GABRA5 GABRA6 GABRB1 GABRB2 GABRB3 GABRG1 GABRG2 GABRG3 GABRD GABBR1 GABBR2 GPHN ARHGEF9 LHFPL4 NLGN2 NLGN1 NLGN3 SLC12A5 SLC12A2 GABARAP GABARAPL1 GABARAPL2',
 'GRIA1 GRIA2 GRIA3 GRIA4 GRIN1 GRIN2A GRIN2B DLG4 DLG2 DLG3 STXBP1 RIMS2 SV2A GRIP1 PICK1 CACNG2 CNIH2 SYNGR1 SHANK1 SHANK2 SHANK3 SYNGAP1 NPTX1 NPTX2 NPTXR NTRK2 BDNF DLGAP1 DLGAP2 VGF SST PVALB RELN TAC1 SST CHODL GAD1 GAD2 SLC17A7',
 'MYO5A MYH10 MYH9 MYO5B NADK2 NADK LRP1 VLDLR LDLR APP BACE1 MAPT MFGE8 CD47 SIRPA APOE OLR1 FOS JUN ARC NPAS4 EGR1 RAB11A ATP2B2 WWC1 PRKCI PRKCZ SARM1 NAMPT NMNAT2 NMNAT1 NMNAT3 NMRK1 NMRK2 CD38 QPRT NADSYN1 NNT ATP5F1A MDH2 IDH2 SIRT1 SIRT3 PARP1 PARP2 PINK1 SLC25A51 SLC25A1 SLC25A10 SLC25A11 SLC25A12 CLU TMEM97 PGRMC1 SORL1 RAB5A RAB5B RAB5C RAB7A VPS35 BIN1 TREM2 CTSB CTSD SQSTM1 TFEB LAMP1 LAMP2 UNC13A UNC13B PCSK1 PCSK2 FURIN SCG2 SCG3 CHGB CHGA NRN1 FRMPD4 KALRN TRIO SYP DNM1 SLC6A1 SLC32A1 YWHAG GFAP AIF1 ITGAM CD68 C1QA C3 NRGN',
 'RORB SATB2 CUX1 CUX2 TBR1 BCL11B FEZF2 FOXP2 CTGF ENPP2 COL15A1 CCK CALB1 CALB2 VIP LAMP5 LHX6 SOX6 PAX6 GRIK1 GRIK2 RBFOX3 RBFOX1 GRIK3 SYT2 SYT1 SLC1A2 SLC1A3 RPLP0 PPIA RPL13A TBP ACTB GAPDH TUBB3 NEFL MAP2 S100B MBP PDGFRA GJA1 SLC2A1 SLC2A3 TXN TXN2 TXNRD2 PRDX3 GSR GPX4 GCLC GCLM GSS G6PD PGD TALDO1 TKT HSP90AA1 HSP90AB1 HSPA1A HSPA1B UCHL1 ATP1A3 NXPH1 NXPH2 SDK1 CBLN2 CBLN4']
 return set(' '.join(panels+list(PANEL.values())).split())
def run(only=None):
 rows=[];g=genes()
 w,raw=weights()
 targets=set(raw.gen[raw.aceptada])|extra()
 ix=g.index[g.simbolo.isin(targets)&~g.simbolo.duplicated(keep=False)].to_numpy()
 assert np.array_equal(g.index,g.columna_0)
 labs=g.simbolo.iloc[ix].to_numpy(dtype=str)
 print('disponibles',len(ix),len(targets),flush=True)
 save(pd.DataFrame({'gen':sorted(targets),'en_sea':[k in labs for k in sorted(targets)]}),'sea_panel')
 order=['L23-IT.h5ad','Sst.h5ad','Pvalb.h5ad','L5-IT.h5ad','L4-IT.h5ad','L6-IT.h5ad','Astrocyte.h5ad']
 files=order+[x for x in sorted(L.archivo.unique()) if x not in order]
 for file in files:
  if only and file.split('.')[0] not in only:continue
  block=L.loc[L.archivo.eq(file)].sort_values('fila_0')
  path=sea_file('pseudobulk/'+file)
  cache=C/('sea_'+path.stem+'.npz')
  cached=False;src=DESC.loc['pseudobulk/'+file].sha256
  if cache.exists():
   with np.load(cache,allow_pickle=False) as t:
    cached=np.array_equal(t['labs'],labs) and t['source'].item()==src and len(t['tot'])==len(block)
  with h5py.File(path) as f:
   assert np.array_equal(f['var/index'].asstr()[:],g.simbolo.to_numpy()),file
   assert np.array_equal(f['var/gene_ids'].asstr()[:],g.Ensembl.to_numpy()),file
   assert np.array_equal(block.fila_0,np.arange(len(block))) and f['X'].shape[0]==len(block)
   for key,col in [('Donor ID','Donor ID'),('Brain Region','Brain Region'),('Number of nuclei','n'),('method','method'),('experiment_component_failed','experiment_component_failed'),('Subclass','Subclass'),('sample_name','sample_name'),('Supertype','Supertype')]:
    a=np.asarray(readcol(f['obs'],key))
    assert np.array_equal(a,block[col].to_numpy()),(file,col)
   if not cached:
    m=np.empty((len(block),len(ix)),np.uint32)
    rows0=f['X'].chunks[0]
    by=rows0*max(1,270//rows0)
    for start in range(0,len(block),by):
     v=f['X'][start:start+by]
     t=v.astype(np.uint32)
     assert np.array_equal(t,v) and np.array_equal(t.sum(axis=1),block.suma_X.iloc[start:start+by].to_numpy())
     m[start:start+by]=t[:,ix]
    z=np.load(B/'integrado/matrices'/(path.stem+'.npz'))['X']
    cmp=np.zeros((len(z),len(ix)),np.int64)
    np.add.at(cmp,block.fila_npz_0.to_numpy(),m)
    assert np.array_equal(cmp,z[:,ix])
    tmp=cache.with_suffix('.partial.npz')
    np.savez_compressed(tmp,labs=labs,source=np.array(src),m=m,tot=block.suma_X.to_numpy(np.int64))
    tmp.replace(cache)
  rows.append(dict(archivo=file,filas=len(block),nucleos=block.n.sum(),genes=len(labs),sha256=src,salida=digest(cache)))
  print(file,len(block),'cache' if cached else 'ok',flush=True)
 if not only:save(rows,'sea_integridad')
if __name__=='__main__':run(sys.argv[1:] or None)
