"""Barrido dentro del precursor y entre familias. Mismo número de personas por comparación."""
from vf_proyeccion import *
from vf_pep_persona import solve,design,selection,prep
from itertools import combinations
SELECTION=['SST','VGF','TAC1','SCG2','SCG3','NPY','CCK','CRH','CHGA','CHGB','PCSK1','PCSK2','RPH3A','NRN1','VAMP2','GAD2']
PANEL=['SST','VGF','TAC1','NPY','CCK']
def indices(labels,groups=None,exclude=None):
 names=np.asarray(labels)
 if groups is None:
  i=np.arange(len(names))
  if exclude:i=i[~np.isin(names,exclude)]
  a,b=np.triu_indices(len(i),k=1)
  return i[a],i[b]
 q=pd.Series(np.asarray(groups))
 c=[]
 for k,v in q.groupby(q,sort=True).indices.items():
  if len(v)<2:continue
  i,j=np.triu_indices(len(v),k=1)
  c.append(np.c_[v[i],v[j]])
 return np.vstack(c).T
def bilinear(z,B):
 # Filas de B indexadas por las 1.727 formas completas.
 e=z.E@B
 delta=z.delta@B
 t=z.est@B
 s=z.other@B
 a=e.T@e-delta.T@z.U@delta
 b=a+t.T@z.D@t-s.T@z.M@s
 assert np.diag(a).min()>0 and np.diag(b).min()>0
 return a,b,t,s
def norms(M,i,j,how):
 diag=np.diag(M)
 v=diag[i]+diag[j]+2*how*M[i,j]
 assert v.min()>0
 return v
def screens(dif,err,df):
 assert (err>0).all()and np.isfinite(dif).all()
 p=2*stats.t.sf(abs(dif)/err,df)
 assert (p>0).all()
 return dif,err,p
def clinical(z,B,i,j,how=-1):
 A,H,C,G=bilinear(z,B)
 a=norms(A,i,j,how)/(z.n-8)
 h=norms(H,i,j,how)/(z.n-7)
 comps={'alta':L[4],'baja':-L[1],'media':.5*(L[4]-L[1]),'interaccion':L[4]+L[1]}
 for j1,v in comps.items():
  b=v@C
  yield j1,screens(b[i]+how*b[j],np.sqrt(a*(v@z.K@v)),z.n-8)
 for j1,u in enumerate(TERM):
  yield u,screens(G[j1,i]+how*G[j1,j],np.sqrt(h*z.W[j1,j1]),z.n-7)
def processing(m,x,i,j):
 for k in ['alta','baja','interaccion','conjunta']:
  ix=selection(m,k)
  X,A=design(m,k)
  bb,U,E,_,df,_=solve(X,A,x.loc[ix].to_numpy(dtype=float))
  # No se requiere la matriz rectangular de todos los pares por 102.
  se=np.sqrt(((U[:,i]-U[:,j])**2).sum(axis=0))
  yield k,screens(bb[i]-bb[j],se,df)
def panel_results(name,labels,groups,pairs,out,statsgen,focus=False):
 i,j=pairs
 labels=np.asarray(labels)
 base=pd.DataFrame({'a':labels[i],'b':labels[j]})
 stat=list(statsgen)
 allps=np.array([v[2]for _,v in stat])
 p=allps.ravel()
 adj=holm(p).reshape(allps.shape);q=bh(p).reshape(allps.shape)
 sums=[];entries=[]
 if groups is None:
  sel=np.isin(labels[i],SELECTION)&np.isin(labels[j],SELECTION)
 elif type(groups)==str:
  sel=(labels[i]=='SCG2')&(labels[j]=='SCG3')
  assert sel.sum()==1
 else:
  base['simbolo']=np.asarray(groups)[i]
  assert (np.asarray(groups)[i]==np.asarray(groups)[j]).all()
  sel=base.simbolo.isin(SELECTION).values
 for k,(term,(b,se,p))in enumerate(stat):
  ph=holm(p);pb=bh(p)
  top=np.argsort(p)[:30];ix=sel.copy();ix[top]=True
  chart=base.loc[ix].copy()
  chart['term']=term
  chart['efecto']=b[ix];chart['ee']=se[ix];chart['p']=p[ix]
  chart['bh']=pb[ix];chart['holm']=ph[ix];chart['holm_todo']=adj[k,ix];chart['bh_todo']=q[k,ix]
  chart['puesto']=stats.rankdata(p,method='min')[ix]
  chart['pares']=len(p)
  entries.append(chart)
  sums.append(dict(pregunta=name,term=term,pares=len(p),min_p=p.min(),bh05=np.sum(pb<.05),holm05=np.sum(ph<.05),bh_global05=np.sum(q[k]<.05),holm_global05=np.sum(adj[k]<.05),a=labels[i[top[0]]],b=labels[j[top[0]]],coef=b[top[0]],ee=se[top[0]]))
 t=pd.concat(entries,ignore_index=True)
 save0(t,out,'pares_'+name)
 return pd.DataFrame(sums)
def test_details(z,genes,w):
 # Cada signo ordena las familias del mismo conjunto de cinco.
 sets={'SST':'SST14'}
 base=pd.DataFrame({j:w[sets.get(j,j)]for j in PANEL})
 p=[]
 for pair in combinations(PANEL,2):
  pos=[j for j in PANEL if not j in pair]
  lab='-'.join(pair)
  p.append((base[pos].mean(axis=1)-base[list(pair)].mean(axis=1)).rename('menos_'+lab))
 for omit in PANEL:
  pos=[i for i in PANEL[:3] if i!=omit]
  neg=[i for i in PANEL[3:] if i!=omit]
  p.append((base[pos].mean(axis=1)-base[neg].mean(axis=1)).rename('sin_'+omit))
 v=pd.concat(p,axis=1)
 assert np.allclose(v['menos_NPY-CCK'],w['VGF_SST_TAC1_resto'])
 return details(z,v.to_numpy(),v.columns)
def run_pairs(src,out):
 m,x,f,a,b=loadq(src)
 d=matrix(a,b)
 genes,z,models=group_public(m,x,f,d)
 w=basis(genes)
 u=test_details(z,genes,w)
 save0(u,out,'pares_cinco')
 names=d.ids.loc[d.n==102,'id_pub'].values
 cols=genes.ne('*').values
 allfam=pd.get_dummies(genes,dtype=float).drop(columns=['*'])
 allfam=allfam.sort_index(axis=1)
 allfam/=allfam.sum(axis=0)
 raw=allfam.to_numpy()
 assert raw.shape==(1727,409)
 sums=[]
 for key,X,nam,groups in [('morgan_todas',raw,allfam.columns,None),('morgan_intra',np.eye(len(genes))[:,cols],names[cols],genes.iloc[cols].values)]:
  i,j=indices(nam,groups)
  sums.append(panel_results(key,nam,groups,(i,j),out,clinical(z,X,i,j)))
 for key in ['VGF','SST']:
  # Se compara ese numerador con la media de todas las parejas restantes.
  nm=allfam.columns.drop(key)
  mat=(allfam[nm].to_numpy()-allfam[key].values[:,None])*(-.5)
  i,j=indices(nm)
  sums.append(panel_results('morgan_'+key,nm,key,(i,j),out,clinical(z,mat,i,j,1)))
 yy,_=prep(x,f,'media')
 subset=f.publicada & f.unica
 for key,X,nam,groups in [('quinn_todas',yy,yy.columns,None),('quinn_intra',x.loc[:,subset],f.id_pub.loc[subset],f.gen.loc[subset])]:
  i,j=indices(nam,groups)
  assert len(i)in [205120,48427],len(i)
  sums.append(panel_results(key,nam,groups,(i,j),out,processing(m,X,i,j)))
 tbl=pd.concat(sums,ignore_index=True)
 save0(tbl,out,'pares_resumen')
 return tbl
if __name__=='__main__':
 v=run_pairs([Path('fuentes'),Path('../resistencia19/literatura')],Path('res'))
 print(v[v.term.isin(['media','conjunta','cogn_global_lv'])].round(5).to_string(index=False))
