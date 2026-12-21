from integrar_sea import *
import gzip, csv
def prepare():
 panel=pd.read_csv(out/'expresion_panel.tsv.gz',sep='\t')
 obs=pd.read_csv(out/'indice_bibliotecas.tsv.gz',sep='\t')
 assert not obs.duplicated(['Brain Region','Supertype','library_prep']).any()
 obs['matriz']=obs['archivo'].str.replace('.h5ad','.npz',regex=False)
 ks=['matriz','fila_npz_0']
 a=obs[~obs.experiment_component_failed].groupby(ks).agg(nucleos=('Number of nuclei','sum'),bibliotecas=('library_prep','nunique'),supertipos=('Supertype','nunique'),filas=('_index','size'),protocolos=('method',lambda s:'|'.join(sorted(set(s)))),suma_X=('suma_X','sum')).reset_index()
 cod=pd.read_csv(out/'genes.tsv',sep='\t').simbolo.to_list()
 use=[g for g in panel if g in cod]
 pos=[cod.index(g) for g in use]
 assert len(use)==87
 tmp=panel[['id','Brain Region','Subclass']+ks].merge(a,on=ks,validate='1:1')
 all_tables=[]; incidence=[]
 (out/'correcciones').mkdir(exist_ok=True)
 for file,t in obs.groupby('archivo'):
  path=file.replace('.h5ad','.npz')
  m=np.load(d/path)['X']
  orig=panel.loc[panel.matriz==path].sort_values('fila_npz_0')
  assert np.array_equal(m.sum(axis=1),orig.suma_X) and np.array_equal(m[:,pos],orig[use].to_numpy())
  bad=t.loc[t.experiment_component_failed]
  idx=np.sort(bad.fila_npz_0.unique())
  mm=np.zeros((len(idx),len(cod)),dtype='uint64')
  if len(idx):
   mapping={num:j for j,num in enumerate(idx)}
   with h5py.File('sea/pseudobulk/'+file,'r',rdcc_nbytes=32*1024**2) as f:
    x=f['X']
    for i in range(0,len(bad),128):
     sub=bad.iloc[i:i+128]
     b=x[sub.fila_0.to_numpy(),:].astype('uint64')
     for k,j in enumerate(sub.fila_npz_0):mm[mapping[j]]+=b[k]
   assert mm.sum()==bad.suma_X.sum() and (m[idx]>=mm).all()
   np.savez_compressed(out/'correcciones'/path,filas=idx,restar=mm.astype('uint32'))
   m[idx]-=mm.astype('uint32')
  tab=tmp[tmp.matriz==path].copy().reset_index(drop=True)
  full=m[tab.fila_npz_0.to_numpy()]
  assert np.array_equal(full.sum(axis=1),tab.suma_X) and m.sum()==full.sum()
  all_tables.append(pd.concat([tab,pd.DataFrame(full[:,pos],columns=use)],axis=1))
  incidence.append([file,len(bad),len(idx),len(m)-len(tab),len(tab)])
  print(file,len(bad),len(idx),len(m)-len(tab),flush=True)
 a=pd.concat(all_tables,ignore_index=True)
 write(a,'expresion_sensibilidad.tsv.gz')
 write(pd.DataFrame(incidence,columns=['archivo','filas_marcadas','grupos_afectados','grupos_que_desaparecen','grupos_disponibles']),'control_bibliotecas.tsv')
 b=a.merge(pd.read_csv(out/'personas.tsv',sep='\t')[['id','casi','adnc']],on='id',validate='m:1')
 b['elegible']=b.casi.notna()&(b.adnc>=2)
 c=b.drop_duplicates(['id','Brain Region']).groupby('Brain Region').agg(personas=('id','nunique'),pendiente=('casi','count'),pendiente_AD_intermedia_alta=('elegible','sum')).reset_index()
 write(c,'cobertura_sensibilidad.tsv')
 print(c.to_string(index=False),len(a),a.nucleos.sum(),flush=True)
if __name__=='__main__':prepare()
