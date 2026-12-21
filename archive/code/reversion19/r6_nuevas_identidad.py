from scipy import sparse
from r6_nuevas_pares import *
from r6_pan_completo import load_all
from r6_pan import trained
from r6_pan_local import V3
ABSENCE='SST PVALB VIP LAMP5 SNCG PAX6 CHRNA4 NPY CHRNA2 KCNJ2 SFTA3 C1QL2 HOMER3 LINC00507 CTXN3 RPL9P17 CHODL LHX6 GAD1 GAD2 SLC32A1 VGF NRXN3'.split()
BASE=('Sst','Pvalb','Vip','Lamp5')
def ref(classes,common):
 z={cl:load_all(cl)['MTG',V3] for cl in classes}
 ids=z['Sst'][0].index
 for cl,(q,x)in z.items():ids=ids.intersection(q.index)
 assert len(ids)>=45
 names=x.columns[x.columns.isin(common)]
 names=names[~names.isin(set(trained().index)|set(terms().gen)|set(ABSENCE))]
 assert len(names)>17000 and names.is_unique
 cpms=np.stack([m.loc[ids,names].to_numpy(float)/q.suma_X.loc[ids].to_numpy()[:,None]*1e6 for q,m in z.values()])
 expr=np.log2(cpms+.5)
 rows=[]
 for j,c in enumerate(classes):
  own=expr[j];alt=np.delete(expr,j,axis=0).max(axis=0)
  mu=np.median(cpms[j],axis=0);score=np.median(own-alt,axis=0)
  q=pd.DataFrame(dict(tipo=c,gen=names,n=len(ids),mu=mu,delta=score,mitad=np.median((own+alt)*.5,axis=0),vence=(own>alt).mean(axis=0),clases=len(classes)))
  a=q[(mu>=10)&(score>0)].sort_values(['delta','gen'],ascending=[False,True]).head(100).copy()
  a['puesto']=np.arange(1,len(a)+1)
  print(c,len(a),' '.join(a.gen.head(4)),flush=True)
  rows.append(a)
 f=pd.concat(rows,ignore_index=True)
 assert not f.gen.duplicated().any()
 return f
def measure(x,g,m,U,names):
 gix=g.get_indexer(names);assert (gix>=0).all()
 d=m.loc[U].copy()
 codes,pdix=pd.factorize(d.idp,sort=True)
 A=sparse.csr_matrix((np.ones(len(codes),np.int32),(codes,d.index)),shape=(len(pdix),len(m)))
 vals=(A@x[:,gix]).toarray()
 total=A@m.n.to_numpy()
 n=A@np.ones(len(m))
 assert np.min(total)>0
 y=np.log2(1e6*(vals+.5)/(total[:,None]+1))
 out=pd.DataFrame(y,index=pdix,columns=names)
 d=d.groupby('idp').first().loc[pdix]
 d['nuc']=n
 return d,out
def winners(h,y,n):
 t=h[h.puesto<=n].copy()
 assert t.groupby('tipo').size().min()==n
 v=y[t.gen].to_numpy()
 f=t.mitad.to_numpy()
 for name,z in [('log',v),('rango',stats.rankdata(v,axis=1)/v.shape[1]),('centrado',v-f[None,:])]:
  s=pd.DataFrame(z,index=y.index,columns=t.gen)
  per=pd.DataFrame({cl:s[q.gen].mean(axis=1) for cl,q in t.groupby('tipo')})
  yield name,per
def signed(v):
 n=len(v);a=int((v>0).sum());b=int((v<0).sum())
 return dict(n=n,positivos=a,negativos=b,mediana=np.median(v),media=np.mean(v),p=stats.binomtest(a,a+b).pvalue if a+b else 1.)
def run():
 x,g,d=source297()
 f1=ref(BASE,g);f2=ref(BASE+('Sncg','Pax6'),g)
 f=pd.concat([f1,f2],ignore_index=True)
 save(f,'r6_nuevas_referencia')
 selected=['CHRNA4','NPY','CH_VIP','Sst3','LAMP5','VIP','PVALB','Sst1','Sst2','SstMod']
 out=[];pair=[];res={}
 names=f.gen.unique()
 # Guardar solo la matriz de referencia de las columnas de interés en memoria.
 xs=x[:,g.get_indexer(names)]
 for label in selected:
  t,l=measure(xs,pd.Index(names),d,ms(d)[label],names)
  for cc,h in f.groupby('clases'):
   for n in [10,25,50,100]:
    if h.groupby('tipo').size().min()<n:continue
    for how,s in winners(h,l,n):
     for cut in [10,5,20]:
      e=s[t.nuc>=cut]
      if len(e)<5:continue
      for key,tmp in [('todos',e),('AD',e[t.dx.loc[e.index]=='AD']),('control',e[t.dx.loc[e.index]=='control'])]:
       if len(tmp)<4 or key!='todos'and (cut!=10 or n!=25):continue
       v=tmp.Vip-tmp.Sst
       high=tmp.eq(tmp.max(axis=1),axis=0)
       r=dict(grupo=label,clases=cc,agregacion=how,k=n,umbral=cut,diagnostico=key,**signed(v))
       r.update({'gana_'+c:int(z.sum()) for c,z in high.items()})
       r.update({'media_'+c:z.mean()for c,z in tmp.items()})
       out.append(r)
       if key=='todos':res[(cc,how,n,cut,label)]=v
 for (cc,how,n,cut,label),v in res.items():
  if label!='CHRNA4':continue
  for c in ['NPY','VIP','Sst3','LAMP5','PVALB']:
   k=(cc,how,n,cut,c)
   if k not in res:continue
   vv=(v-res[k]).dropna()
   if len(vv)>=5:pair.append(dict(clases=cc,agregacion=how,k=n,umbral=cut,comparador=c,**signed(vv)))
 a=pd.DataFrame(out);b=pd.DataFrame(pair)
 a['q']=bh(a.p);b['q']=bh(b.p)
 save(a,'r6_nuevas_identidad');save(b,'r6_nuevas_identidad_par')
 print(report(a.query("umbral==10 and k==25 and agregacion=='log' and diagnostico=='todos' and grupo in ['NPY','CHRNA4','Sst3','VIP','LAMP5']"),'grupo clases n mediana positivos p gana_Vip gana_Sst gana_Lamp5 gana_Sncg gana_Pax6',6))
 print(report(b.query("umbral==10 and k==25 and agregacion=='log' and comparador=='NPY'"),None,6))
if __name__=='__main__':run()
