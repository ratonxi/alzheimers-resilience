from integrar_sea import *
import time
dest=Path('data/resiliencia_20261216/regiones')
def extraer(r):
 path=next(dest.glob('SEAAD_'+r+'*final-nuclei*.h5ad'))
 p=pd.read_csv(out/'expresion_panel.tsv.gz',sep='\t')
 p=p[p['Brain Region']==r].reset_index(drop=True)
 dd=pd.read_csv(out/'personas.tsv',sep='\t').set_index('Donor ID').id
 ref=pd.read_csv(out/'genes.tsv',sep='\t',keep_default_na=False)
 t0=time.time()
 with h5py.File(path,'r') as f:
  x=f['layers/UMIs']
  assert x.attrs['encoding-type']=='csr_matrix'
  n,g=x.attrs['shape']
  var=f['var/index'].asstr()[:].tolist()
  assert var==ref.simbolo.tolist()
  genes=[k for k in p.columns if k in var]
  assert len(genes)==87
  col=np.full(g,-1,np.int32)
  col[[var.index(k) for k in genes]]=np.arange(len(genes))
  t=pd.DataFrame({k:leer_obs(f['obs'][k]) for k in ('exp_component_name','Donor ID','Brain Region','Class','Subclass','Supertype','library_prep','method','Used in analysis')})
  assert t.exp_component_name.is_unique and t['Brain Region'].astype(str).eq(r).all()
  t['id']=t['Donor ID'].astype(str).map(dd)
  t['fila_0']=np.arange(n)
  assert t.id.notna().all()
  print(r,n,g,len(t),t.id.nunique(),len(genes),t['Used in analysis'].value_counts().to_dict(),flush=True)
  i=x['indptr'][:].astype('int64')
  assert i[0]==0 and i[-1]==len(x['data']) and (np.diff(i)>0).all()
  depth=np.zeros(n,dtype='uint64')
  a=np.zeros((n,len(genes)),np.uint32)
  for start in range(0,n,2048):
   end=min(n,start+2048);ptr=i[start:end+1]
   index=x['indices'][ptr[0]:ptr[-1]]
   v=x['data'][ptr[0]:ptr[-1]]
   assert np.isfinite(v).all() and (v>0).all() and np.array_equal(v,np.rint(v)) and index.min()>=0 and index.max()<g
   depth[start:end]=np.add.reduceat(v,ptr[:-1]-ptr[0],dtype=np.float64)
   target=col[index]
   hit=np.flatnonzero(target>=0)
   rows=np.searchsorted(ptr[1:]-ptr[0],hit,side='right')+start
   a[rows,target[hit]]=v[hit].astype('uint32')
   if start%(2048*50)==0:print(start,round(time.time()-t0),flush=True)
  t['UMIs']=depth;t['genes_detectados']=np.diff(i)
  t.to_csv(dest/(r+'_indice.tsv.gz'),sep='\t',index=False,compression={'method':'gzip','compresslevel':2})
  np.savez_compressed(dest/(r+'_panel.npz'),UMIs=a,genes=np.array(genes))
  keys=['id','Brain Region','Subclass']
  base=t[keys].astype(str)
  group=base.groupby(keys,observed=True).ngroup().to_numpy()
  ix=base.drop_duplicates().sort_values(keys).reset_index(drop=True)
  assert np.array_equal(ix.id.to_numpy()[group],t.id)
  sums=np.zeros((len(ix),len(genes)),np.uint64)
  hits=np.zeros_like(sums)
  np.add.at(sums,group,a)
  np.add.at(hits,group,a>0)
  ix['nucleos']=np.bincount(group);ix['suma_X']=np.bincount(group,weights=depth).astype('uint64')
  comp=ix.merge(p[keys+['nucleos','suma_X']+genes],on=keys,validate='1:1',how='left',suffixes=['','_publicado'])
  print('cuentas',len(p),len(comp),len(ix),int((comp.nucleos!=comp.nucleos_publicado).sum()),int((comp.suma_X!=comp.suma_X_publicado).sum()),int((sums!=comp[genes].to_numpy()).sum()),flush=True)
  assert len(ix)==len(p)==len(comp) and (comp.nucleos==comp.nucleos_publicado).all() and (comp.suma_X==comp.suma_X_publicado).all() and np.array_equal(sums,comp[genes].to_numpy())
  write(pd.concat([ix,pd.DataFrame(hits,columns=genes)],axis=1),r+'_nucleos_con_senal.tsv.gz')
  write(pd.DataFrame([[r,n,g,t.id.nunique(),len(ix),len(genes),int(depth.sum()),'OK']],columns=['region','nucleos','genes','personas','grupos','genes_panel','UMI','coincide_con_agregados']),r+'_integridad.tsv')
if __name__=='__main__':extraer(sys.argv[1])
