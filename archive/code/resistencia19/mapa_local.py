from mapa_auditar import *
from itertools import product
from scipy.special import comb
cx=['SST','PVALB','VIP','NPY']
def metrics(d,n,far,gw,tot):
 z=[]
 for m in [n,far]:
  a=d.loc[m];pos=gw[m];t=tot[m]
  if pos.sum()<20:return None
  x={'GAD_pos':pos.mean(),'n':len(a),'gad':pos.sum(),'mol':t.sum(),'gad1':a.GAD1.sum(),'gad2':a.GAD2.sum(),'prof_sin':(t-a[cx].sum(axis=1)).mean()}
  for k in cx:
   y=a[k].to_numpy(dtype=float)
   x[k+'_pos']=y[pos].astype(bool).mean()
   x[k+'_por_mol']=y.sum()/t.sum()
   x[k+'_por_cel']=y.sum()/len(y)
   x[k+'_por_gad']=y.sum()/(x['gad1']+x['gad2'])
   x[k+'_n']=int((y[pos]>0).sum())
  z.append(x)
 return z
def prepare():
 big=pd.read_parquet(XDIR/'celdas.parquet')
 ls=[('placas',lesions(21).query("label=='b-am'")),('ovillos',lesions(22))]
 print([(n,len(t)) for n,t in ls],flush=True)
 a=[];b=[];c=[];profiles=[]
 for sample,d in big.groupby('sample'):
  if sample=='AD001':continue
  tot=d.iloc[:,8:].sum(axis=1).to_numpy(float)
  gw=(d.GAD1+d.GAD2>0).to_numpy();assert gw.sum()>0
  mat=d[['cell_X','cell_Y']].to_numpy()
  tr=cKDTree(mat)
  w=(d.SLC17A7+d.RORB+d.LAMP5).to_numpy(float);my=(d.PLP1+d.MOG+d.OPALIN).to_numpy(float)
  # Excluye la propia célula del vecindario. El indicador se usa en sensibilidad.
  nei=tr.query(mat,k=51,workers=2)[1][:,1:]
  wm=w[nei].sum(1);mm=my[nei].sum(1)
  grey=(wm>0)&((wm+1)/(1+mm)>=np.median((wm+1)/(1+mm)))
  aux=pd.DataFrame({'sample':sample,'cell_num':d.cell_num,'gad':gw,'grey':grey,'wm':wm,'mm':mm,'tot':tot})
  for target,z in ls:
   p=z[z['sample']==sample];m=len(p)
   if m==0:continue
   v=p[['x','y']].to_numpy()
   low=mat.min(0);high=mat.max(0)
   co=[sample,target,m]
   for xy in [v,(high+low-v),np.c_[v[:,0],high[1]+low[1]-v[:,1]],np.c_[high[0]+low[0]-v[:,0],v[:,1]],v[:,::-1]]:
    dist=tr.query(xy)[0]*np.sqrt(.1056);co.extend([np.median(dist),np.mean(dist<=50)])
   c.append(co)
   q=cKDTree(v).query(mat)[0]*np.sqrt(.1056)
   aux[target]=q
   for mode,keep in [('tercios',np.ones(len(q),bool)),('vecindario',grey),('100_300',np.ones(len(q),bool)),('tercios_gad',gw)]:
    bounds=np.quantile(q[keep],[1/3,2/3]) if mode!='100_300' else [100.,300.]
    n=(q<=bounds[0])&keep;far=(q>=bounds[1])&keep
    scores=metrics(d,n,far,gw,tot)
    if not scores:continue
    for where,y in zip(['cerca','lejos'],scores):
     a.append({'muestra':sample,'lesion':target,'metodo':mode,'zona':where,'p1':bounds[0],'p2':bounds[1],**y})
  profiles.append(aux)
  print(sample,len(d),int(gw.sum()),int(grey.sum()),flush=True)
 save(pd.DataFrame(c,columns=['muestra','lesion','puntos']+[x+y for x in ['real','rot180','refy','refx','ejes'] for y in ['_med','_50']]),'nl_orientacion')
 save(pd.DataFrame(a),'nl_resumen')
 pd.concat(profiles).to_parquet(XDIR/'distancias.parquet',index=False)
def paired(v,seed=881):
 v=np.array(v,float);v=v[np.isfinite(v)]
 n=len(v);assert n<=16
 if n<3:return [n,*[np.nan]*6]
 dif=np.mean(v);sl=np.array(list(product([-1,1],repeat=n)))@v/n
 p=np.mean(np.abs(sl)>=np.abs(dif)-1e-12)
 ci=np.quantile(np.random.default_rng(seed).choice(v,size=(19999,n),replace=True).mean(1),[.025,.975])
 return [n,int((v<0).sum()),dif,*ci,np.median(v),p]
def sumtest():
 t=read(R/'nl_resumen.tsv')
 res=[]
 for (les,mode),g in t.groupby(['lesion','metodo']):
  for ok in ['todos','sin_AD012']:
   h=g[g.muestra.ne('AD012')] if ok=='sin_AD012' else g
   if 'AD012' not in set(g.muestra) and ok=='todos':continue
   a=h[h.zona=='cerca'].set_index('muestra').sort_index();b=h[h.zona=='lejos'].set_index('muestra').sort_index()
   assert (a.index==b.index).all()
   for k in ['GAD_pos','prof_sin']+[z+w for z in cx for w in ['_pos','_por_gad','_por_mol','_por_cel']]:
    res.append([les,mode,ok,k,a[k].mean(),b[k].mean(),a.gad.sum(),b.gad.sum(),a.n.sum(),b.n.sum(),a.p1.median(),a.p2.median(),*paired(a[k]-b[k])])
 z=pd.DataFrame(res,columns=['lesion','metodo','filtro','medida','cerca','lejos','gad_c','gad_l','n_c','n_l','umbral_c','umbral_l','n','menor','dif','inf','sup','mediana','p'])
 ix=(z.metodo=='tercios')&(z.filtro=='sin_AD012')&(z.medida=='SST_pos')
 assert ix.sum()==2
 z.loc[ix,'p_bonf']=np.minimum(1,2*z.loc[ix,'p'])
 z['q_conjunto']=bh(z.p)
 save(z,'nl_local')
 print(z[ix].to_string(index=False),flush=True)
 print(z[z.medida.eq('SST_pos')][['lesion','metodo','filtro','n','menor','dif','inf','sup','p']].round(5).to_string(index=False))
if __name__=='__main__':
 if 'reusar' not in sys.argv:prepare()
 sumtest()
