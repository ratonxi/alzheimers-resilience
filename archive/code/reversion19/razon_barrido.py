from razon_trayectoria import *
from scipy.special import stdtr
def shared_w():
 t=dataw();a=t[(t.modelo==5)&t.ac_unica]
 frames={k:v.set_index('ac').sort_index() for k,v in a.groupby('cohorte')}
 x,y=frames['Banner'],frames['BLSA']
 common=x.index.intersection(y.index)
 same=x.loc[common,'gen']==y.loc[common,'gen']
 assert len(common)==2096 and same.sum()==2091
 ac=common[same]
 return ac,x.loc[ac],y.loc[ac]
def one(tab,ii,jj):
 a,b,d=tab.clo.to_numpy(),tab.chi.to_numpy(),tab.dhi.to_numpy()
 n=tab.df.iloc[0];assert tab.df.eq(n).all()
 t=interval(a[ii],b[ii],d[ii],a[jj],b[jj],d[jj])
 return t,n
def pairs_w():
 ac,x,y=shared_w();ii,jj=np.triu_indices(len(ac),1)
 assert len(ii)==2185095
 v,n=one(x,ii,jj);w,m=one(y,ii,jj)
 p,q=pooled(v,n,w,m);d=np.sign(v)
 rx=v/np.sqrt(n+v**2);ry=w/np.sqrt(m+w**2)
 a=pd.DataFrame(dict(i=ii.astype(np.int16),j=jj.astype(np.int16),Banner=rx,BLSA=ry,p_Banner=2*stdtr(n,-abs(v)),p_BLSA=2*stdtr(m,-abs(w)),p_max=p,p_z=q))
 a['min_r']=np.maximum(np.minimum(rx,ry),np.minimum(-rx,-ry))
 for b in ['p_z','p_max']:
  a['bonf_'+b]=np.minimum(1.,a[b]*len(a))
  a['q_'+b]=bh(a[b])
  a['orden_'+b]=stats.rankdata(a[b],method='min').astype(np.int32)
 a['orden_min_r']=stats.rankdata(-a.min_r,method='min').astype(np.int32)
 a.to_parquet(C/'razon_barrido.parquet',index=False)
 save(x[['gen']].reset_index(),'razon_ac')
 selectw(a,x)
 select2(a,x)
def printpair(t,x,oriented=False):
 # When unoriented, first entry in printed pair is the one that has a positive projection difference in Banner.
 a=t.copy();ii=a.i.to_numpy();jj=a.j.to_numpy()
 swap=a.Banner.to_numpy()<0 if not oriented else np.zeros(len(a),bool)
 a['izq']=x.index.to_numpy()[np.where(swap,jj,ii)]
 a['der']=x.index.to_numpy()[np.where(swap,ii,jj)]
 a['pareja']=x.gen.loc[a.izq].reset_index(drop=True).str.cat(x.gen.loc[a.der].reset_index(drop=True),sep='/').to_numpy()
 a['invertido']=swap
 for col in ['Banner','BLSA']:a.loc[swap,col]*=-1
 return a
def addfocus(a,x):
 keys=(a.i.to_numpy().astype(int)*len(x)+a.j.to_numpy()).astype(int)
 pos={v:i for i,v in enumerate(x.index)}
 mask=np.zeros(len(a),bool)
 for title,u,v,group in terms():
  if u in pos and v in pos:
   i=pos[u];j=pos[v]
   mask|=keys==min(i,j)*len(x)+max(i,j)
   if keys.max()>len(x)*len(x):mask|=keys==max(i,j)*len(x)+min(i,j)
 return mask
def selectw(a,x):
 cond=addfocus(a,x)|a.orden_p_max.le(100)|a.orden_p_z.le(100)|a.orden_min_r.le(100)
 t=printpair(a[cond].sort_values('orden_p_max'),x)
 save(t,'razon_criba')
 print(report(t.head(5),'pareja Banner BLSA p_max p_z bonf_p_z q_p_z',8))
 rows=[]
 for col in ['p_max','p_z']:
  rows.append(dict(prueba=col,m=len(a),pmin=a[col].min(),bmin=a['bonf_'+col].min(),qmin=a['q_'+col].min(),bonf=a['bonf_'+col].lt(.05).sum(),bh=a['q_'+col].lt(.05).sum(),dir=a.min_r.gt(0.).sum(),maxmin=a.min_r.max()))
 print(report(pd.DataFrame(rows),None,10));save(rows,'razon_criba_total')
def select2(a,x):
 u=tab('mapas_proteinas');z=x.index.get_indexer(u.ac)
 r=pd.read_parquet(C/'orden_dp.parquet',columns=['a','b','auc26','auc25','auc','p_rango26','p_rango25','p_rango'])
 s=pd.read_parquet(C/'mapas_dos.parquet',columns=['a','b','p26','p25','d26','d25','p'])
 assert r[['a','b']].equals(s[['a','b']])
 r=pd.concat((r,s.drop(columns=['a','b'])),axis=1)
 r['i']=z[r.a];r['j']=z[r.b]
 r=r[(r.i>=0)&(r.j>=0)].copy()
 m=int((z>=0).sum());assert len(r)==m*(m-1)
 n=len(x);k1=np.minimum(r.i,r.j).to_numpy();k2=np.maximum(r.i,r.j).to_numpy()
 ids=(k1*(2*n-1-k1))//2+(k2-k1-1)
 prop=a.iloc[ids].reset_index(drop=True)
 assert np.array_equal(k1,prop.i) and np.array_equal(k2,prop.j)
 flip=np.where(r.i.to_numpy()<r.j.to_numpy(),1,-1)
 t=r.reset_index(drop=True)
 for key in ['Banner','BLSA']:t[key]=prop[key]*flip
 t['min_r']=np.minimum(t.Banner,t.BLSA)
 for key in ['p_max','p_z']:
  v=t['tray_'+key]=np.where(t.min_r>0,prop[key]/2,1.)
  for name,k in [('U','p_rango'),('W','p')]:
   col=name+'_'+key
   t[col]=np.maximum(t[k],v)
   t['orden_'+col]=stats.rankdata(t[col],method='min').astype(np.int32)
   t['bonf_'+col]=np.minimum(1.,len(t)*t[col])
   t['q_'+col]=bh(t[col])
 t['r80']=t.auc.ge(.8)&t.min_r.gt(0)
 t['orden_80']=t.min_r.where(t.r80).rank(ascending=False,method='min')
 t.to_parquet(C/'razon_mapas.parquet',index=False)
 focus=addfocus(t,x)
 # Both orientations of the short-list are kept.
 i=t.i.to_numpy();j=t.j.to_numpy()
 pos={v:k for k,v in enumerate(x.index)}
 for title,left,right,group in terms():
  if left in pos and right in pos:focus|=(i==pos[left])&(j==pos[right])|(i==pos[right])&(j==pos[left])
 cond=t.orden_U_p_max.le(100)|t.orden_U_p_z.le(100)|t.orden_80.le(100)|t.orden_W_p_max.le(100)|t.orden_W_p_z.le(100)|focus
 r=printpair(t[cond].sort_values('U_p_max'),x,True)
 save(r,'razon_dos_mapas')
 rows=[]
 for col in ['U_p_max','U_p_z','W_p_max','W_p_z']:
  rows.append(dict(prueba=col,n=m,m=len(t),pmin=t[col].min(),bmin=t['bonf_'+col].min(),qmin=t['q_'+col].min(),bonf=t['bonf_'+col].lt(.05).sum(),bh=t['q_'+col].lt(.05).sum(),dir=t.min_r.gt(0.).sum(),f80=t.r80.sum(),maxmin=t.loc[t.r80,'min_r'].max()))
 print(report(pd.DataFrame(rows),None,9));save(rows,'razon_dos_total')
 for y in [r.nsmallest(4,'U_p_max'),r.nsmallest(4,'U_p_z'),r.nsmallest(4,'orden_80')]:
  print(report(y,'pareja auc26 auc25 Banner BLSA U_p_max U_p_z q_U_p_z',7))
if __name__=='__main__':pairs_w()
