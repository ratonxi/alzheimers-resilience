from precision_modalidades import *
def main():
 t=visits()
 d=pd.read_parquet(DATA/'atac_orden.parquet')
 a=pd.read_parquet(DATA/'rna_final.parquet')
 def libs(d):
  f=d[(~d.multi)&d.ok&d.id.isin(t.index)&d['sub'].isin(INH+EXC)].copy()
  q=f.assign(sst=f['sub'].eq('Sst')).groupby(['id','lib'],observed=True).sst.agg(['size','sum']).reset_index()
  q=q[q['size']>=100];q=q[q.groupby('id')['size'].transform('size')>=2]
  return q
 R=libs(a);A=libs(d)
 shared=sorted(set(R.id)&set(A.id))
 out=[];summary=[]
 for label,J in [('todas',shared),('ACT',sorted(set(shared)&set(ids)))]:
  rng=np.random.default_rng(515)
  k=len(J);M=4999
  print(label,k,flush=True)
  if k<6:continue
  # Cada repetición escoge dos bibliotecas distintas por persona y modalidad, de forma aleatoria.
  entries=[]
  for source in [R,A]:
   arr=[]
   for w in J:
    X=source.loc[source.id.eq(w),['size','sum']].to_numpy(dtype=int)
    q=np.argsort(rng.uniform(size=(M,len(X))),axis=1)[:,:2]
    arr.append(X[q])
   entries.append(np.stack(arr))
  mats=np.stack(entries,axis=2)
  n=mats[:,:,:,:,0];sst=mats[:,:,:,:,1]
  assert n.shape==(k,M,2,2)
  common=n.min(axis=(2,3),keepdims=True)
  for source in ['original','equiparada']:
   draw=rng.hypergeometric(sst,n-sst,common) if source=='equiparada' else sst
   y=np.log((draw+.5)/((common if source=='equiparada' else n)+1))
   full=np.log((sst+.5)/(n+1))
   r=[]
   # Variación entre particiones y remuestreo de personas, con orientación de los pares elegida de nuevo.
   ib=rng.integers(0,k,size=(k,M));ic=np.arange(M)[None,:]
   for j,tag in enumerate(['RNA','ATAC']):
    w=y[:,:,j,0];v=y[:,:,j,1]
    between=corr_2d(w,v)
    u=w[ib,ic];v1=v[ib,ic];q=corr_2d(u,v1)
    r.append(q)
    out.append([label,source,tag,k,M,*median(between),*median(q)])
   diff=r[0]-r[1]
   summary.append([label,source,k,*median(diff),(diff>0).mean()])
 a=pd.DataFrame(out,columns='casos profundidad metodo personas experimentos rot_li rot_med rot_ls rem_li rem_med rem_ls'.split())
 b=pd.DataFrame(summary,columns='casos profundidad personas dif_li dif_med dif_ls positiva'.split())
 save(a,'precision_pares');save(b,'precision_pares_dif')
 print(a.round(3).to_string(index=False),b.round(3).to_string(index=False),sep='\n')
if __name__=='__main__':main()
