from r7_syp_itg import *
import re,gzip
def genome(src):
 rows=[]
 with gzip.open(src/'gencode.v33.annotation.gtf.gz','rt')as f:
  for line in f:
   if not '\tgene\t'in line:continue
   v=line.split('\t')
   if '_'in v[0]:continue
   c=dict(re.findall('([a-z_]+) "([^"]+)"',v[8]))
   if '_PAR_Y'in c['gene_id']:continue
   rows.append([c['gene_id'].split('.')[0],c['gene_name'],v[0],int(v[4])-int(v[3])+1,c['gene_type']])
 d=pd.DataFrame(rows,columns=['idgene','name','chr','bp','biotipo'])
 assert d.idgene.is_unique
 return d
def annotate(path,src):
 with h5py.File(path)as h:
  genes=pd.DataFrame(dict(gen=h['var/index'].asstr()[:],idgene=h['var/gene_ids'].asstr()[:]))
 g=genes.merge(genome(src),on='idgene',validate='1:1',how='left')
 assert g.name.notna().mean()>.95 and g.gen.is_unique
 # Intervalos de longitud definidos sin usar ningún contraste clínico. Grupos disjuntos.
 b=pd.cut(g.bp.fillna(0),[-1,0,5000,20000,100000,500000,np.inf],labels=['sin_bp','corto','menor','medio','largo','muy_largo']).astype('str')
 outside=~g.gen.isin(MARKS+['RPH3A','SYP','SYT1','CCK'])
 outside&=~g.gen.str.startswith(('MT-','RPS','RPL'))&g.gen.ne('MALAT1')
 B={key:outside&g.biotipo.eq('protein_coding')&b.eq(key)for key in list(dict.fromkeys(b))if key!='sin_bp'}
 B.update(dict(mito=g.gen.str.startswith('MT-'),ribo=g.gen.str.startswith(('RPS','RPL'))&g.biotipo.eq('protein_coding'),lnc=g.biotipo.eq('lncRNA')&outside,no_coding=g.biotipo.ne('protein_coding')&outside,glia=g.gen.isin('AQP4 GFAP SLC1A2 SLC1A3 OLIG1 MOG MBP MOBP CLDN5 AIF1 CX3CR1 PTPRC CSF1R C1QA C1QB C1QC PLP1 PDGFRA'.split()),otros=g.gen.isin('PVALB VIP SLC17A7 CUX2 RORB SATB2 FEZF2 BCL11B NRGN'.split()),malat=g.gen.eq('MALAT1')))
 return g,pd.DataFrame(B,dtype=np.int32)
def whole(path,src,cache):
 p=cache/'perfiles_anchos.npz'
 if p.exists():return
 start=time.monotonic()
 t=load(cache);a=pd.read_parquet(cache/'seleccion_syp_3_0_base.parquet')
 take=np.zeros(len(t),bool);take[a.pos]=True;take[a.neg]=True
 take|=t.region.eq('ITG').to_numpy()
 idx=np.flatnonzero(take)
 genes,B=annotate(path,src)
 print('filas',len(t),'ampliadas',len(idx),'grupos',B.sum().to_dict(),flush=True)
 M=sparse.csr_matrix(B.to_numpy())
 with h5py.File(path)as h:
  assert np.array_equal(field(h,'sample_id'),t.key)
  raw=h['layers/UMIs'];ptr=raw['indptr'][:];n=len(t)
  assert len(ptr)==n+1
  X=np.zeros((n,len(B.columns)),np.int32)
  nn=int(np.sum(np.diff(ptr)[take]))
  sub_indices=np.empty(nn,dtype=np.uint16)
  sub_values=np.empty(nn,dtype=np.uint16);p0=0
  assert len(genes)<65535
  for i in range(0,n,1600):
   j=min(n,i+1600);lo=ptr[i];hi=ptr[j];ii=raw['indices'][lo:hi];v=raw['data'][lo:hi]
   w=sparse.csr_matrix((v.astype(np.int32),ii,ptr[i:j+1]-lo),shape=(j-i,len(genes)))
   assert np.array_equal(w.data,v) and w.data.min()>=1
   assert np.array_equal(w.sum(axis=1).A1,t.u.iloc[i:j])
   X[i:j]=(w@M).toarray()
   sub=w[take[i:j]];end=p0+sub.nnz
   if end>p0:
    assert sub.data.max()<=65535
    sub_indices[p0:end]=sub.indices;sub_values[p0:end]=sub.data;p0=end
   if i%32000==0:print(j,'de',n,'en',round(time.monotonic()-start,1),flush=True)
 assert p0==nn and np.all(X>=0)
 ixptr=np.r_[0,np.diff(ptr)[take].cumsum()]
 tmp=p.with_suffix('.tmp.npz')
 np.savez(tmp,keys=B.columns.to_numpy(str),names=genes.gen.to_numpy(str),x=X,idx=idx,tr=ixptr,i=sub_indices,v=sub_values)
 genes.to_parquet(cache/'perfiles_genes.parquet',index=False)
 tmp.replace(p)
 print('Listo',p.stat().st_size,flush=True)
def additional(t,cache):
 p=cache/'perfiles_anchos.npz';g=pd.read_parquet(cache/'perfiles_genes.parquet')
 with np.load(p,allow_pickle=False)as f:
  assert np.array_equal(f['names'],g.gen.to_numpy())
  q=pd.DataFrame(f['x'],columns=f['keys'])
  idx=f['idx']
  m=sparse.csr_matrix((f['v'].astype(np.int32),f['i'].astype(np.int32),f['tr']),shape=(len(idx),len(g)))
  cols=pd.Index(g.gen).get_indexer(LIST)
  assert min(cols)>=0 and np.array_equal(m[:,cols].toarray(),t.loc[idx,LIST].to_numpy())
 assert len(t)==len(q)
 return g,q,idx,m
if __name__=='__main__':
 from origenes import C,F,OLD
 whole(OLD/SST,F,C/'r7_auditoria')
