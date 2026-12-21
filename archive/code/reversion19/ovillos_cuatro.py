from ovillos_clases import *
from ovillos_tests import scalar,info,project,profiles,delta
from sea_long import meta_l
def profiles_by_cell(tag,group):
 r=[];n=[];number=[]
 for i in range(16):
  b=np.load(ROOTM/f'{tag}_{i}.npz')
  sel=[CLASSES.index(j) for j in group]
  r.append(b['y'][sel])
  n.append(b['n'][sel])
 return np.stack(r),np.stack(n)
def equalized(tag,group):
 counts=[];n=[]
 for i in range(16):
  b=np.load(ROOTM/f'{tag}_{i}.npz')
  sel=[FIXED.index(q) for q in group]
  counts.append(b['bins'][sel]);n.append(b['binn'][sel])
 z=np.stack(counts);n=np.stack(n)
 bins=np.repeat(np.minimum(n[::2],n[1::2]),2,axis=0)
 return np.einsum('ijk,ijkl->ijl',bins/np.maximum(n,1),z),bins.sum(2)
def expected(A):
 grams=np.log2(.5+1.e6*A/np.maximum(A.sum(axis=2,keepdims=True),1))
 return grams.mean(axis=1)
def medians(X):return np.minimum(np.median(X[::2],axis=0),np.median(X[1::2],axis=0))
def symmetric(y,n,idx,g):
 # within-person contrast of two class-standardized expression profiles
 cp=y[:,:,idx]/y.sum(axis=2,keepdims=True)*1.e6
 w=n/n.sum(axis=1,keepdims=True)
 e0=cp[::2];e1=cp[1::2];w0=w[::2];w1=w[1::2]
 def agg(a,b):return np.log2(.5+np.einsum('ij,ijk->ik',a,b))
 u=agg(w0,e0);v=agg(w1,e1);a=agg(w0,e1);b=agg(w1,e0)
 tab=[]
 within=.5*((a-u)+(v-b));between=.5*((b-u)+(v-a));change=v-u
 assert np.allclose(within+between,change)
 for key,vals in [('observado',change),('clase',within),('mezcla',between)]:
  tab.extend([dict(gen=name,componente=key,**scalar(x)) for name,x in zip(g,vals.T)])
 return tab
def long_project(w,A,z):
 g=w.dropna().index.intersection(A.columns).intersection(z.dropna().index)
 c=z.loc[g].copy()
 c['uno']=1.
 p=np.linalg.pinv(c.values)
 r=w[g].to_numpy(dtype=float)
 v=pd.Series(r-c.values@(p@r),index=g)
 return project(v,A)
def main():
 h=np.load(C/'ovillos_somas.npz')
 g=pd.Index(h['genes'])
 exc=excluded()
 pid=panel();exid=pid.loc[pid.simbolo.isin(exc),'Ensembl']
 elig=~g.isin(exc)&~pd.Index(h['ids']).str.split('.').str[0].isin(exid)&~g.duplicated(keep=False)
 print('genes',len(g),int(elig.sum()))
 gene=g[elig]
 symbols=[s for s in TARGET if s in gene]
 assert set(FIVE).issubset(symbols)
 idx=np.array([np.flatnonzero(g==k)[0] for k in symbols])
 genes0=meta_l().reindex(gene)
 prof=profiles()
 cov=[];rows=[];comp=[];decomp=[];norms=[]
 for tag in ['principal','asignada','calidad','confia']:
  for label,group in [('cuatro',FIXED),('L23_L5',[FIXED[0],FIXED[2]])]+[(k,[k]) for k in FIXED]:
   m,n=profiles_by_cell(tag,group)
   if label=='cuatro':
    assert np.array_equal(n.sum(axis=1)[::2].sum(),n[::2].sum())
   for depth in ([False,True] if tag in ['principal','asignada'] else [False]):
    if depth:m,n=equalized(tag,group)
    j=np.minimum(n[::2],n[1::2]).min(axis=1)
    for lower in [20,10,50]:
     valid=j>=lower
     cv=dict(filtro=tag,grupo=label,profundidad='igual' if depth else 'inicial',minimo=lower)
     cov.append(cv|dict(pares=valid.sum(),mediana=np.median(j),minimo_comun=j.min(),aceptados=valid.sum()>=6))
     if valid.sum()<6:continue
     Y=m[np.repeat(valid,2)];N=n[np.repeat(valid,2)]
     X=expected(Y)[:,elig]
     c=medians(Y.sum(axis=1)[:,elig])
     d=pd.DataFrame(X,columns=gene)
     A=delta(d)
     for v in symbols:
      f=info('BA9',v,A[v],c[gene.get_loc(v)],'por_clase')
      rows.append(cv|f)
     if lower!=20:continue
     if label in ['cuatro','L23_L5']:decomp.extend([cv|a for a in symmetric(Y,N,idx,symbols)])
     N0=np.log2((Y[:,:,idx]+.5)/N[:,:,None]).mean(axis=1)
     for name,v in zip(symbols,(N0[1::2]-N0[::2]).T):norms.append(cv|info('BA9',name,v,0.,'por_soma'))
     for name in ['soma','L23','L4','L5','placa_soma','placa_neurita']:
      tt=A[gene[c>=5]]
      comp.append(cv|dict(firma=name,longitud='sin',**project(prof[name],tt)))
      if name=='soma':
       w=pd.DataFrame({'length':np.log2(genes0.length),'nivel':d.mean(axis=0)})
       comp.append(cv|dict(firma=name,longitud='con',**long_project(prof[name],tt,w)))
   print(tag,label,flush=True)
 cc=pd.DataFrame(cov);df=pd.DataFrame(rows)
 for id0,sub in df[df.gen.isin(FIVE)].groupby(['filtro','grupo','profundidad','minimo']):
  df.loc[sub.index,'holm5']=holm(sub.p)
 df['holm']=holm(df.p)
 save(cc,'ovillos_clase_n');save(df,'ovillos_clase')
 save(comp,'ovillos_clase_firmas');save(decomp,'ovillos_clase_reparto');save(norms,'ovillos_clase_soma')
 print(report(df[(df.minimo==20)&(df.gen.isin(FIVE))&(((df.filtro=='asignada')&(df.grupo=='cuatro'))|((df.filtro=='principal')&(df.grupo=='L2/3 IT')))],'filtro grupo profundidad gen n cambio positivos p holm5'))
 print(report(pd.DataFrame(comp).query('grupo=="cuatro" and firma=="soma"'),'filtro profundidad longitud n genes r b positivos p'))
if __name__=='__main__':main()
