from identidad import build,rare
from extraer import GEN,NGEN,RNAFILE
from estadistica import *
from programas import *
ZPATH=DATA/'sst_4000.npz'
def calc():
 r=build();ok=(~r.multi&r.accept&(r.pred==0)&(r.n>=4000)).to_numpy()
 p=P.index.get_indexer(r.id)
 assert p.min()>=0
 z=np.zeros((len(P),NGEN),np.float64)
 n=np.bincount(p[ok],minlength=len(P));st=time.time()
 with h5py.File(RNAFILE,'r') as h:
  X=h['layers/UMIs'];ip=X['indptr'][:]
  assert np.array_equal(h['var/index'].asstr()[:],GEN.simbolo)
  for i in range(0,len(r),4096):
   j=min(len(r),i+4096);ix=np.where(ok[i:j])[0]
   if len(ix):
    a=ip[ix+i];b=ip[ix+i+1]
    sel=slice(a[0],b[-1]);c=X['indices'][sel];d=X['data'][sel]
    seq=np.concatenate([np.arange(lo-a[0],hi-a[0],dtype=np.int32) for lo,hi in zip(a,b)])
    rr=np.repeat(i+ix,(b-a).astype(np.int32))
    y=rare(r.n.to_numpy()[rr],d[seq],4000)
    np.add.at(z,(p[rr],c[seq].astype(np.int32)),y)
   if i%163840==0:print('RNA',j,round(time.time()-st,1),flush=True)
 a=read(R/'partes_valores_ARN.tsv')
 a=a[(a.grupo=='RNA_pred')&(a.tipo=='Sst')].set_index('id')
 rows=P.index.get_indexer(a.index)
 assert np.array_equal(n[rows],a.n4)
 assert np.allclose(z[rows,GEN.index[GEN.simbolo=='SST'][0]],a.d4)
 np.savez(ZPATH,z=z,n=n,ids=P.index.to_numpy(dtype=str))
def tests():
 d=np.load(ZPATH);assert np.array_equal(P.index,d['ids'])
 a=read(R/'partes_valores_ARN.tsv')
 a=a[(a.grupo=='RNA_pred')&(a.tipo=='Sst')].set_index('id')
 rows=P.index.get_indexer(a.index);z=d['z'][rows];n=d['n'][rows]
 f=z/n[:,None]
 ok=((z>0).mean(axis=0)>=.5)&(z.sum(axis=0)/n.sum()>=.001)
 f=f[:,ok];z=z[:,ok]
 g=GEN[ok].reset_index(drop=True).copy();g['media']=f.mean(axis=0)
 g['media_global']=z.sum(axis=0)/n.sum();g['dispersion']=f.std(axis=0)
 y=np.log((z+.5)/(n+1)[:,None])
 j=g.index[g.simbolo=='SST'][0]
 assert np.allclose(y[:,j],np.log(a.detection))
 v=np.log(g[['media','dispersion']].to_numpy());v=(v-v[j])/v.std(axis=0);dist=np.sqrt((v**2).sum(axis=1))
 g['distancia']=dist;g['vecino']=np.argsort(dist).argsort()
 assert g.vecino.iloc[j]==0
 allres=[]
 for nm,cov in [('tau',AGE),('calidad',AGE+Q),('copatologia',AGE+CO)]:
  c=P.loc[a.index,cov];x=P.loc[a.index,'tau_MTG'].rank(pct=True)
  ix=c.notna().all(axis=1);h,df=proj(c[ix])
  mx=h@x[ix].to_numpy();my=h@y[ix];r=unorm(mx)@unorm(my)
  p=stats.t.sf(abs(r)*np.sqrt((df-1)/(1-r**2)),df-1)*2
  fq=np.expm1(.5*(mx@my)/(mx@mx))*100
  rank=lambda u:(stats.rankdata(u,method='min').astype(int))
  g['efecto_'+nm]=fq;g['p_'+nm]=p;g['q_'+nm]=bh(p);g['r_'+nm]=r;g['orden_'+nm]=rank(fq)
  for size in [100,500,1000,len(g)-1]:
   comp=((g.vecino<=size)&(g.vecino>0)).to_numpy()
   dif=y[:,j]-np.median(y[:,comp],axis=1)
   rr=pr(x,dif,c,True)
   allres.append((nm,len(g),size,ix.sum(),fq[j],np.median(fq[comp]),(fq[comp]<=fq[j]).sum(),r[j],(r[comp]<=r[j]).sum(),p[j],g['q_'+nm][j],*rr[1:5],np.expm1(.5*rr[5])*100))
 keep=['SST','SLC32A1','GAD1','GAD2','LHX6','SLC6A1','NPY','PVALB','VIP','CHODL','NRN1','GRIA1','GRIA2','NAMPT','NMNAT2','SARM1']
 cols=['ajuste','genes','vecinos','n','cambio','mediana','mas_cambio','r','mas_r','p','q','r_norm','p_norm','li_norm','ls_norm','cambio_norm']
 summ=pd.DataFrame(allres,columns=cols)
 save(g,'especificidad');save(summ,'especificidad_resumen')
 print(summ.round(4).to_string(index=False))
 print(g[g.simbolo.isin(keep)][['simbolo','media','dispersion','efecto_tau','p_tau','q_tau','orden_tau','efecto_calidad']].round(5).to_string(index=False))
if __name__=='__main__':
 if not ZPATH.exists():calc()
 tests()
