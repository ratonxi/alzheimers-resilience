from identidad import *
from estadistica import stats as stt
def detail(ata=False):
 d=raw();r=build(ata)
 pgs=[];sensitivity=[]
 for gene,ctype in [('SST','Sst'),('PVALB','Pvalb'),('VIP','Vip'),('CUX2','L2/3 IT'),('RORB','L4 IT')]:
  k=CLASSES.index(ctype)
  if ata:groups=[('ATAC_pred',r.multi & r.aaccept,r.apred)]
  else:groups=[('RNA_pred',~r.multi&r.accept,r.pred),('RNA_atlas',~r.multi,r.truth),('multi_pred',r.multi&r.accept,r.pred)]
  for label,valid,pred in groups:
   base_den=r[valid&(pred<18)&(pred>=0)].groupby('id').size()
   idx=valid&(pred==k)
   tmp=r[idx].copy();tmp['cnt']=d.loc[idx,gene].to_numpy(dtype=float)
   tmp['hit']=(tmp.cnt>0).astype(float);tmp['umi']=tmp.n
   tmp['u4']=rare(tmp.umi.to_numpy(),tmp.cnt.to_numpy(),4000)
   tab=tmp.groupby('id').agg(nt=('cnt','size'),mol=('cnt','sum'),sumumi=('umi','sum'),hits=('hit','sum'),n4=('u4','count'),d4=('u4','sum'),meanumi=('umi','median'))
   tab=tab[(tab.nt>=20)&(tab.n4>=15)].copy()
   tab['f']=tab.nt/base_den.loc[tab.index]
   tab['raw']=tab.hits/tab.nt;tab['detection']=tab.d4/tab.n4
   tab['relative']=tab.mol/tab.sumumi*1e6
   if ((tab[['f','raw','detection','relative']]<=0).any().any()):
    print('ceros suavizados',label,ctype,(tab[['f','raw','detection','relative']]<=0).sum().to_dict())
    tab['raw']=(tab.hits+.5)/(tab.nt+1);tab['detection']=(tab.d4+.5)/(tab.n4+1);tab['relative']=(tab.mol+.5)/(tab.sumumi+1)*1e6
   tab['grupo']=label;tab['tipo']=ctype;tab['den']=base_den.loc[tab.index];pgs.append(tab.reset_index())
   for measurement in ('detection','relative','raw'):
    z=np.log(tab[['f',measurement]].to_numpy())
    z=np.c_[z,z.sum(axis=1)]
    for key,cov in [('tau',AGE),('calidad',AGE+Q),('copatologia',AGE+CO)]:
     co=P.loc[tab.index,cov].to_numpy();tau=P.loc[tab.index,'tau_MTG'].rank(pct=True).to_numpy()
     # Cambio de p25 a p75, misma persona como unidad de remuestreo para ambas partes.
     keep=np.isfinite(co).all(1);x=np.c_[np.ones(len(tab)),tau,co][keep];zz=z[keep]
     b=(np.linalg.pinv(x)@zz)[1]*.5
     rgen=np.random.default_rng(12681);ii=rgen.integers(len(x),size=(5999,len(x)))
     boot=(np.linalg.pinv(x[ii])@zz[ii])[:,1,:]*.5
     assert np.allclose(b[0]+b[1],b[2])
     for a,name in enumerate(['fraccion','marcador','producto']):
      lo,hi=np.quantile(boot[:,a],[.025,.975])
      diff=np.delete(np.arange(len(tab)),0)
      values=[(np.linalg.pinv(np.delete(x,j,axis=0))@np.delete(zz,j,axis=0))[1,a]*.5 for j in range(len(x))]
      sensitivity.append([label,ctype,key,measurement,name,len(x),b[a],*list(100*np.expm1([b[a],lo,hi,min(values),max(values)]))])
   if ctype=='Sst':
    zx=np.log(tab[['f','detection']]);jj=tab.index.intersection(ids)
    if len(jj)>10:
     c=P.loc[jj,BASE];y=P.loc[jj,'casi']
     print(label,len(jj),'CASI fraccion | expresion',np.round(pr(y,zx.loc[jj,'f'],np.c_[c,zx.loc[jj,'detection']],True),4),'CASI expresion | fraccion',np.round(pr(y,zx.loc[jj,'detection'],np.c_[c,zx.loc[jj,'f']],True),4))
 res=pd.DataFrame(sensitivity,columns=['grupo','tipo','ajuste','medida','parte','n','log_cambio','cambio','li','ls','min_sin','max_sin'])
 suffix='ATAC' if ata else 'ARN'
 save(pd.concat(pgs),'partes_valores_'+suffix)
 save(res,'partes_'+suffix)
 print(res[(res.tipo=='Sst')&(res.ajuste.isin(['tau','calidad']))&(res.medida=='detection')].round(3).to_string(index=False))
if __name__=='__main__':detail('--atac' in sys.argv)
