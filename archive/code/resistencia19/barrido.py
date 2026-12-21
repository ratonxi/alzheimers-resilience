from respuesta import *
from scipy.stats import t as tdist
def mat_pr(X,y,x,c):
 # x = escasez. Se busca r(X,x|c)>0 y r(X,y|x,c)>0
 A,d1=proj(c)
 B,d2=proj(np.c_[c,x])
 vx=A@X;vy=B@X
 r1=unorm(A@x)@unorm(vx);r2=unorm(B@y)@unorm(vy)
 p1=tdist.sf(r1*np.sqrt((d1-1)/np.maximum(1e-8,1-r1**2)),d1-1)
 p2=tdist.sf(r2*np.sqrt((d2-1)/np.maximum(1e-8,1-r2**2)),d2-1)
 return r1,r2,p1,p2,np.maximum(p1,p2)
def whole():
 charts=[];top=[];sum0=[]
 for typ in CLASSES:
  users,X,n=load(typ);ii=ids.intersection(users[n>=10])
  if len(ii)<30:continue
  ar=X[users.get_indexer(ii)]
  ok=((ar>=5).mean(0)>=.5)&((ar>0).mean(0)>=.75)
  gg2=GD.loc[ok].reset_index(drop=True)
  V=np.log2(.5+1e6*ar[:,ok]/ar.sum(1,keepdims=True))
  u=mat_pr(V,P.loc[ii,'casi'].values,-odds(mtg).loc[ii].values,P.loc[ii,BASE].values)
  z=pd.DataFrame({'tipo':typ,'n':len(ii),'gen':gg2.simbolo,'ensembl':gg2.Ensembl,'indice':gg2.columna_0,'media':V.mean(0),'sd':V.std(0),'r1':u[0],'r2':u[1],'p1':u[2],'p2':u[3],'p':u[4],'q_tipo':bh(u[4])})
  charts.append(z)
  print(typ,len(ii),len(z),round(z.p.min(),8),z.nsmallest(1,'p').gen.iloc[0])
 z=pd.concat(charts,ignore_index=True);z['q']=bh(z.p)
 save(z.nsmallest(200,'p'),'barrido_top')
 save(z.groupby('tipo').agg(n=('n','min'),genes=('gen','size'),min_p=('p','min'),min_q=('q','min'),min_q_tipo=('q_tipo','min')).reset_index(),'barrido_totales')
 z.to_parquet(DATA/'barrido.parquet',index=False)
 print('total',len(z),z.ensembl.nunique(),z.q.min())
 # Comprobar finalistas en otras regiones sin agregar a los donantes
 out=[]
 for typ,t in z.groupby('tipo'):
  test=t.nsmallest(12,'p')
  for reg,tab in T.items():
   if not ((inter.Subclass==typ)&(inter['Brain Region']==reg)).any():continue
   users,X,n=load(typ,reg)
   ii=S.intersection(users[n>=10]).intersection(tab.index[tab.N>=1000])
   if len(ii)<14:continue
   Z=X[users.get_indexer(ii)]
   m=np.log2(.5+1.e6*Z[:,test.indice.to_numpy()]/Z.sum(1,keepdims=True))
   rs=mat_pr(m,P.loc[ii,'casi'].values,-odds(tab).loc[ii].values,P.loc[ii,BASE].values)
   for j,row in enumerate(test.itertuples()):out.append([typ,row.gen,row.ensembl,reg,len(ii),row.q,*[f[j] for f in rs]])
 save(pd.DataFrame(out,columns=['tipo','gen','ensembl','region','n','q_desc','r1','r2','p1','p2','p']),'barrido_regiones')
if __name__=='__main__':whole()
