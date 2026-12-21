from picos import *
def verify():
 meta=pd.read_parquet(DATA/'atac_deep.parquet')
 print(meta.groupby(['multi','ok'])[['peaks','frag','leidos']].median())
 print(meta[['peaks','frag','leidos']].corr(method='spearman'))
 rows=[]
 with h5py.File(AT,'r',rdcc_nbytes=32*1024**2) as h:
  g=h['X'];ptr=g['indptr'][:];b=g['indices']
  print(g['data'].compression,g['data'].shape,g['data'].dtype)
  for start in np.linspace(0,len(meta)-96,20,dtype=int):
   j=start+96
   sl=slice(ptr[start],ptr[j]);v=g['data'][sl];i=b[sl]
   for o in range(start,j):
    s=slice(ptr[o]-sl.start,ptr[o+1]-sl.start)
    if ptr[o]==ptr[o+1]:continue
    a=v[s];z=i[s];rows.append((o,len(a),(a==0).sum(),len(np.unique(z)),a.sum(),a.min(),a.max(),(a%2!=0).sum()))
 t=pd.DataFrame(rows,columns=['fila','n','cero','unicos','suma','mn','mx','impares']).set_index('fila').join(meta[['peaks','frag','multi','ok']])
 print('duplicados',np.sum(t.n!=t.unicos),'ceros',t.cero.sum(),'impares',t.impares.sum(),t.mn.min())
 print(t.groupby(['multi','ok'])[['n','unicos','peaks','suma','frag']].median())
 print('comparación',np.mean(t.peaks==t.n),np.mean(t.suma==2*t.frag),np.mean(t.suma==2*t.peaks))
 save(t.reset_index(),'auditoria_picos')
 print(meta.groupby(['multi','ok']).agg(n=('id','size'),mínimo=('leidos','min'),maximo=('leidos','max')))
 print(meta[(meta.leidos<1)&meta.ok].shape)
if __name__=='__main__':verify()
