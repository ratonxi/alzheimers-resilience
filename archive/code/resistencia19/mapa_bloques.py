from mapa_local import *
def matched(d,key,method,where,conds,onlygad):
 # Comparamos los dos lados de cada estrato con peso proporcional a la media armónica de su tamaño.
 sel=(where>=0)
 if onlygad:sel&=d.gad.to_numpy()
 cells=d.loc[sel].copy();side=where[sel]
 if len(cells)<10:return None
 marks=['SST','PVALB','VIP','NPY']
 matrix=cells[marks].to_numpy(float)
 if onlygad:matrix=(matrix>0).astype(float)
 matrix=np.c_[matrix,cells[['gad','GAD1','GAD2','tot']].to_numpy(float)]
 group=pd.factorize(pd.MultiIndex.from_arrays([np.asarray(x)[sel] for x in conds]))[0]
 m=(group.max()+1)*2
 j=2*group+side
 counts=np.bincount(j,minlength=m).reshape(-1,2)
 ok=(counts.min(axis=1)>0)
 counts=counts[ok]
 if counts.sum(axis=0).min(initial=1e6)<20 or len(counts)<1:return None
 weight=counts.prod(axis=1)/counts.sum(axis=1);weight/=weight.sum()
 sums=np.stack([np.bincount(j,weights=w,minlength=m) for w in matrix.T],axis=-1).reshape(-1,2,matrix.shape[1])[ok]
 avg=(weight[:,None,None]*sums/counts[:,:,None]).sum(axis=0)
 near,far=avg[0],avg[1]
 a=[]
 for i,typ in enumerate(marks):
  vals=[('presencia',1)] if onlygad else [('cel',np.ones(2)),('GAD',avg[:,5]+avg[:,6]),('total',avg[:,7])]
  for den,base in vals:
   if not np.all(np.asarray(base)>0):continue
   v=avg[:,i]/base
   a.append([key,method,typ,den,*counts.sum(axis=0),*np.bincount(side,minlength=2),len(counts),*v])
 return a
def run():
 x=pd.read_parquet(XDIR/'celdas.parquet',columns=['sample','cell_num','cell_X','cell_Y','SST','PVALB','VIP','NPY','GAD1','GAD2'])
 t=pd.read_parquet(XDIR/'distancias.parquet')
 x=x.merge(t,on=['sample','cell_num'],how='inner',validate='1:1')
 x=x[x['sample']!='AD012']
 out=[];audit=[]
 for name,d in x.groupby('sample'):
  pos=d[['cell_X','cell_Y']].to_numpy()*np.sqrt(.1056)
  mx=d.placas.to_numpy();a,b=np.quantile(mx,[1/3,2/3])
  third=np.select([mx<=a,mx>=b],[0,1],-1)
  grey=np.floor(np.log2((d.wm+1)/(d.mm+1))).clip(-4,4).to_numpy()
  others=d.tot-(d.GAD1+d.GAD2+d.SST+d.PVALB+d.VIP+d.NPY)
  assert (others>=0).all()
  depth=np.digitize(others,[1,3,6,10,20])
  signal=np.minimum(3,d.GAD1+d.GAD2).to_numpy()
  for flag in [False,True]:
   gm=[signal] if flag else []
   for method,where,conds in [('tercios',third,[np.zeros(len(d))]),('tercios_entorno',third,[grey]),('tercios_ajuste',third,[grey,depth]+gm)]:
    out.extend(matched(d,name,method,where,conds,flag) or [])
   for cut,limit in [(50,150),(100,300),(200,600)]:
    where=np.select([mx<cut,mx<=limit],[0,1],-1)
    for width in [600,1200]:
     bx,by=np.floor(pos/width).T
     for adj,conds in [('pos',[bx,by]),('perfil',[bx,by,grey,depth]+gm)]:
      out.extend(matched(d,name,f'{cut}_{limit}um_{width}_{adj}',where,conds,flag) or [])
  for where in [0,1]:
   f=d[third==where]
   s=f.SST>0;g=f.gad
   audit.append([name,where,len(f),s.sum(),g.sum(),(s&g).sum(),f.SST.sum(),f.loc[g,'SST'].sum(),f.loc[g,'tot'].sum()])
 df=pd.DataFrame(out,columns=['muestra','metodo','gen','escala','n_c','n_l','totc','totl','estratos','cerca','lejos'])
 save(df,'nl_bloques_muestra')
 audit=pd.DataFrame(audit,columns=['muestra','lado','n','sst','gad','ambos','mol_sst','mol_sst_gad','mol_gad'])
 save(audit,'nl_casos')
 summ=audit.groupby('lado').sum(numeric_only=True);save(summ.reset_index(),'nl_recuento');print(summ.to_string())
 rows=[]
 for (m,k,e),g in df.groupby(['metodo','gen','escala']):
  rows.append([m,k,e,g.n_c.sum(),g.n_l.sum(),g.n_c.sum()/g.totc.sum(),g.n_l.sum()/g.totl.sum(),g.cerca.mean(),g.lejos.mean(),*paired(g.cerca-g.lejos)])
 z=pd.DataFrame(rows,columns=['metodo','gen','escala','n_c','n_l','cob_c','cob_l','cerca','lejos','n','menor','dif','inf','sup','mediana','p'])
 z['q']=bh(z.p);save(z,'nl_bloques')
 print(z[(z.gen=='SST')&z.escala.isin(['presencia','GAD'])][['metodo','escala','n','cob_c','cob_l','dif','p','q']].round(5).to_string(index=False))
if __name__=='__main__':run()
