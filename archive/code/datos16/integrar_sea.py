"""Convertir los pseudobulk oficiales. Conservar los conteos de las bibliotecas originales y el índice."""
from pathlib import Path
import sys,ast
sys.path.insert(0,str(Path(__file__).parent/'vendor'))
import pandas as pd,numpy as np,h5py
out=Path('integrado');out.mkdir(exist_ok=True)
d=out/'matrices';d.mkdir(exist_ok=True)
def write(tab,name):
 tab.to_csv(out/name,sep='\t',index=False,encoding='utf-8')
def leer_obs(a):
 if isinstance(a,h5py.Group):
  vals=a['categories']
  return pd.Categorical.from_codes(a['codes'][:],categories=vals.asstr()[:] if vals.dtype.kind=='O' else vals[:])
 return a.asstr()[:] if a.dtype.kind=='O' else a[:]
def datos():
 dd=pd.read_excel('sea/tablas/sea-ad_cohort_donor_metadata_072524.xlsx').set_index('Donor ID').sort_index()
 cc=pd.read_excel('sea/tablas/sea-ad_cohort_harmonized_cognitive_scores_20241213.xlsx')
 z=pd.read_csv('../hito/entrada/seattle.csv')
 assert len(z)==len(dd)==84 and z.id.tolist()==['S%02d'%j for j in range(1,len(dd)+1)]
 assert z.edad.tolist()==dd['Age at Death'].tolist()
 assert np.allclose(cc.groupby('Donor ID').first().reindex(dd.index).slope_zcasi_irt0.values,z.casi,equal_nan=True)
 dd['id']=z.id.to_list()
 write(z.drop(columns=['n_celulas','umis']).merge(dd.reset_index()[['id','Donor ID','APOE Genotype','Cognitive Status','LATE','Highest Lewy Body Disease','Total Microinfarcts (not observed grossly)','Overall AD neuropathological Change']],on='id',validate='1:1'),'personas.tsv')
 assert set(cc['Donor ID'])<=set(dd.index)
 write(cc.merge(dd.id,on='Donor ID',validate='m:1'),'visitas.tsv')
 print('Visitas',len(cc),'ACT',z.casi.count(),'Donantes',len(dd),flush=True)
 return dd,z
def barrido(dd,z):
 sets=ast.literal_eval(next(t.value for t in ast.parse(Path('../replica_20261216/resil84422.py').read_text(encoding='utf-8-sig')).body if isinstance(t,ast.Assign) and getattr(t.targets[0],'id',None)=='SETS'))
 sets['exploracion adicional']='NAMPT NMNAT1 NMNAT2 NMNAT3 SARM1 WWC1 PRKCZ NMRK1 NMRK2 CD38 PARP1 CREB1 BDNF DLG2 GRIA1 GRIA2 CAMK2A NPTX1 NPTXR NRGN GAP43 SV2A CPLX1 CPLX2 SYNGAP1 APOE RELN KCTD17 LAMP5 AQP4 MAPT APP PSEN1 PSEN2 SORL1 CLU BIN1 ABCA7 PLCG2 RBFOX3 MAP2'.split()
 panel=sorted({x for v in sets.values() for x in v})
 all_meta=[];all_groups=[];qc=[];base=None
 for p in sorted(Path('sea/pseudobulk').glob('*.h5ad')):
  with h5py.File(p,'r',rdcc_nbytes=64*1024**2) as f:
   g=f['var/index'].asstr()[:].tolist()
   en=f['var/gene_ids'].asstr()[:].tolist()
   if base is None:
    base=g,en
    write(pd.DataFrame({'columna_0':range(len(g)),'simbolo':g,'Ensembl':en}),'genes.tsv')
    write(pd.DataFrame([[name,k,'ATP5F1A' if k=='ATP5A1' else k,k in g] for name,v in sets.items() for k in v],columns=['grupo','original','preferido','original_presente']),'panel.tsv')
   assert base==(g,en)
   obs=['Donor ID','Brain Region','Class','Subclass','Supertype','sample_name','Number of nuclei','method','RIN','_index','library_prep','experiment_component_failed','APOE Genotype','Braak','Cognitive Status','Overall AD neuropathological Change','Sex','LATE','Highest Lewy Body Disease']
   t=pd.DataFrame({k:leer_obs(f['obs'][k]) for k in obs})
   assert set(t['Donor ID'])<=set(dd.index)
   t['id']=t['Donor ID'].astype(str).map(dd.id)
   for c in obs[12:]:
    a=t[c].astype(str)
    b=t['Donor ID'].astype(str).map(dd[c]).astype(str)
    qc.append([p.stem,c,int((a!=b).sum()),','.join(sorted(set(a[a!=b])))[:110],','.join(sorted(set(b[a!=b])))[:110]])
   t['archivo']=p.name;t['fila_0']=np.arange(len(t))
   assert not t.duplicated(['Donor ID','Brain Region','Supertype','sample_name']).any()
   keys=['id','Brain Region','Subclass']
   for k in keys:t[k]=t[k].astype(str)
   by=t.groupby(keys,observed=True,sort=True)
   ix=by.ngroup().to_numpy()
   tab=by.agg(nucleos=('Number of nuclei','sum'),bibliotecas=('library_prep','nunique'),supertipos=('Supertype','nunique'),filas=('_index','size'),protocolos=('method',lambda s:'|'.join(sorted(set(s))))).reset_index()
   assert np.array_equal(tab.id.to_numpy()[ix],t.id.to_numpy())
   x=f['X'];mat=np.zeros((len(tab),x.shape[1]),np.uint64)
   total=np.zeros(len(t),np.uint64)
   for i in range(0,len(t),256):
    b=x[i:i+256]
    assert np.isfinite(b).all() and b.min()>=0 and np.array_equal(b,np.rint(b))
    ib=b.astype('uint64')
    total[i:i+len(b)]=ib.sum(axis=1)
    for k,j in enumerate(ix[i:i+len(b)]):mat[j]+=ib[k]
   assert mat.sum()==total.sum() and mat.max()<=np.iinfo(np.uint32).max
   t['suma_X']=total;t['fila_npz_0']=ix
   tab['suma_X']=mat.sum(axis=1)
   tab['matriz']=p.stem+'.npz';tab['fila_npz_0']=np.arange(len(tab))
   np.savez_compressed(d/(p.stem+'.npz'),X=mat.astype('uint32'))
   keep=[k for k in panel if k in g]
   assert all(g.count(k)==1 for k in keep)
   tab=pd.concat([tab,pd.DataFrame(mat[:,[g.index(k) for k in keep]],columns=keep)],axis=1)
   all_meta.append(t.drop(columns=obs[12:]));all_groups.append(tab)
   print(p.name,len(t),len(tab),len(keep),flush=True)
 assert len(all_groups)==29
 write(pd.DataFrame(qc,columns=['archivo','campo','filas_distintas','obs','donantes']),'concordancia.tsv')
 obs=pd.concat(all_meta,ignore_index=True);write(obs,'indice_bibliotecas.tsv.gz')
 a=pd.concat(all_groups,ignore_index=True)
 assert not a.duplicated(['id','Brain Region','Subclass']).any()
 write(a,'expresion_panel.tsv.gz')
 cobertura=a.merge(z[['id','casi','adnc','late','lewy','microinfartos']],on='id',validate='m:1')
 cobertura['elegible']=cobertura.casi.notna()&(cobertura.adnc>=2)
 cobertura['completo']=cobertura.elegible & cobertura[['late','lewy','microinfartos']].notna().all(axis=1)
 b=cobertura.drop_duplicates(['id','Brain Region']).groupby('Brain Region').agg(personas=('id','nunique'),pendiente=('casi','count'),pendiente_AD_intermedia_alta=('elegible','sum'),con_tres_copatologias_medidas=('completo','sum')).reset_index()
 write(b,'cobertura_regional.tsv')
 write(cobertura.groupby(['Brain Region','Subclass']).agg(personas=('id','nunique'),pendiente=('casi','count'),pendiente_AD_intermedia_alta=('elegible','sum'),con_tres_copatologias_medidas=('completo','sum'),nucleos=('nucleos','sum')).reset_index(),'cobertura_subclase.tsv')
 print(b.to_string(index=False),len(a),len(obs),a.nucleos.sum(),obs.experiment_component_failed.sum(),flush=True)
if __name__=='__main__':barrido(*datos())
