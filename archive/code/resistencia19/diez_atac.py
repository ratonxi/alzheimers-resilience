from diez_extraer import *
def process():
 with h5py.File(path('ATAC'),'r') as h:
  z=metadata(h);print(z.columns.tolist(),len(z),flush=True)
  gg=h['var/_index'].asstr()[:]
  a=pd.Series(gg).str.extract(r'^chr([0-9XYM]+):([0-9]+)-([0-9]+)$')
  pos=((pd.to_numeric(a[1])+pd.to_numeric(a[2]))*.5).fillna(-1).astype(int)
  genes=pd.read_parquet(DATA/'hg38.parquet').set_index('gen')
  ref=genes.loc['SST']
  hit=(('chr'+a[0])==ref.chrom)&pos.between(ref.start-50000,ref.end+50000)
  cols=np.flatnonzero(hit)
  print('SST',len(cols),gg[cols].tolist());assert len(cols)
  prom=(abs(pos[hit]-ref.tss)<=2000).to_numpy()
  tags=pd.DataFrame({'sitio':gg[cols],'delta':pos[hit]-ref.tss,'promotor':prom})
  save(tags,'diez_atac_picos')
  x=h['X'];ptr=x['indptr'][:];nb=np.diff(ptr);z['n_leidos']=nb;out=np.zeros((len(z),len(cols)))
  assert nb.min()>0
  lkup=np.full(len(gg),-1,dtype='int16');lkup[cols]=np.arange(len(cols))
  st=time.time()
  for i in range(0,len(z),2048):
   j=min(len(z),i+2048)
   u=lkup[x['indices'].astype('int32')[ptr[i]:ptr[j]]];ix=np.flatnonzero(u>=0)
   rows=np.searchsorted(ptr[i:j+1]-ptr[i],ix,side='right')-1
   out[i+rows,u[ix]]=1
   if i%20480==0:print(i,round(time.time()-st,1),flush=True)
  z['SST']=out.sum(axis=1)*1e4/nb
  z['SST_prom']=out[:,prom].sum(axis=1)*1e4/nb if prom.any() else np.nan
  z['SST_raw']=(out.sum(axis=1)>0).astype(float)
  z['lg_peaks']=np.log(nb)
  z.to_parquet(DATA/'diez_cromatina.parquet',index=False)
  q=z.groupby(['region','method','id']).agg(n=('SST','size'),atac=('SST','mean'),prom=('SST_prom','mean'),anyS=('SST_raw','mean'),logP=('lg_peaks','median')).reset_index()
  q=q.merge(neuro(),how='left',on=['region','id'],validate='m:1')
  q['logT']=np.log(.01+q.tau)
  q.to_parquet(DATA/'grupos_cromatina.parquet',index=False)
  print(q.groupby(['region','method']).agg(n=('n','sum'),personas=('n','size'),suficiente=('n',lambda x:(x>=20).sum())).to_string(),flush=True)
if __name__=='__main__':process()
