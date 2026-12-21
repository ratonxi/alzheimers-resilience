from diez_extraer import *
from rosmap_sst import SST,CalamineWorkbook,L as STUDIES
def panel():
 p=STUDIES/'41586_2024_7871_MOESM4_ESM.xlsx'
 assert hashlib.sha256(p.read_bytes()).hexdigest()==read(R/'memoria_externa_fuentes.tsv').query("archivo==@p.name").sha256.item()
 t=CalamineWorkbook.from_path(str(p)).get_sheet_by_index(1).to_python()
 df=pd.DataFrame(t[1:],columns=t[0]);d=df[df.state.isin(SST)].copy()
 for c in ['avg_log2FC','pct.1','pct.2','p_val_adj']:d[c]=pd.to_numeric(d[c],errors='coerce')
 u=d[(d['avg_log2FC']>0)&(d['pct.1']>=.10)&(d.p_val_adj<.01)].copy()
 v=u[~u.gene.duplicated(keep=False)].copy()
 ref=read(I/'genes.tsv');ref=ref[~ref.simbolo.duplicated(keep=False)]
 v=v[~v.gene.isin(['SST','VGF','NPTX2','KLF5','RSPO3'])&~v.gene.str.match(r'^MT-|^RP[SL][0-9]',na=True)]
 w=v.merge(ref,left_on='gene',right_on='simbolo',validate='one_to_one')
 w=w.sort_values(['state','avg_log2FC','gene'],ascending=[True,False,True]).copy()
 print('disponibles',w.groupby('state').size().to_dict(),flush=True)
 w['orden']=w.groupby('state').cumcount()+1
 w['mitad']=np.where(w.orden%2==1,'A','B')
 w=w[w.orden<=40].copy()
 assert len(w)==160 and w.simbolo.nunique()==160
 save(w[['state','gene','Ensembl','columna_0','avg_log2FC','pct.1','pct.2','p_val_adj','orden','mitad']],'subsst_panel')
 return w,ref
def main():
 w,ref=panel()
 target=w.gene.tolist()+['KLF5','RSPO3','SST']
 idx=ref.set_index('simbolo').loc[target].columna_0.to_numpy(int)
 c=pd.read_parquet(DATA/'diez_sst.parquet')
 pick=(c.method.eq('10Xv3.1')&c.region.isin(['MTG','DFC'])).to_numpy()
 t=c.loc[pick,['id','region','subtipo','n']].copy()
 t['i']=t.groupby(['id','region','subtipo'],observed=True).ngroup()
 nums=t.groupby('i').agg(id=('id','first'),area=('region','first'),subtipo=('subtipo','first'),n=('id','size'),mol=('n','sum'))
 feats=np.zeros((len(nums),len(idx)),np.int64)
 goes=np.full(len(c),-1,dtype=np.int64);goes[pick]=t.i
 with h5py.File(path('RNA'),'r') as h:
  assert np.array_equal(h['var/index'].asstr()[:][idx],target)
  assert np.array_equal(h['obs'][h['obs'].attrs['_index']].asstr()[:],c.key)
  u=h['layers/UMIs'];ptr=u['indptr'][:];nd=len(h['var/index'])
  for i in range(0,len(c),4096):
   j=min(len(c),i+4096)
   z=goes[i:j];use=z>=0
   if not use.any():continue
   loc=slice(ptr[i],ptr[j]);r=ptr[i:j+1]-ptr[i]
   a=u['data'].astype('int32')[loc];b=u['indices'].astype('int32')[loc]
   X=sparse.csr_matrix((a,b,r),shape=(j-i,nd))
   assert np.array_equal(np.ravel(X.sum(axis=1)),c.n.to_numpy()[i:j])
   m=X[use][:,idx].toarray()
   assert np.array_equal(m[:,-1],c.SST.to_numpy()[i:j][use])
   np.add.at(feats,z[use],m)
   if i%32768==0:print(i,len(c),flush=True)
 df=pd.concat([nums,pd.DataFrame(feats,index=nums.index,columns=target)],axis=1)
 assert len(df)==len(nums) and df.n.sum()==pick.sum()
 df.to_parquet(DATA/'subsst_perfiles.parquet',index=False)
 print('agregados',len(nums),nums.n.sum(),flush=True)
if __name__=='__main__':main()
