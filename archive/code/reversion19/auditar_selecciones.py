from auditar_ml import *
def verify(data,p):
 def tab(n):return pd.read_csv(p/('ml_rep_'+n+'.tsv'),sep='\t')
 a=tab('detalle');u=tab('veces')
 g=['particion','universo','metodo','seed']
 b=tab('resultados').set_index(g)
 z=a.groupby(g).agg(AUC_media=('auc','mean'),acierto=('acierto','mean'),n=('n','sum'),k=('pliegue','nunique'))
 assert z.n.eq(382).all() and z.k.eq(10).all() and len(z)==400
 for k in ['AUC_media','acierto']:assert np.allclose(z[k],b.loc[z.index,k],atol=2e-10)
 r=a.query("metodo=='rfe'").groupby(['particion','universo','seed']).n_select.sum()
 assert np.array_equal(r.values,u.groupby(['particion','universo','seed']).veces.sum().values)
 t=tab('estabilidad').set_index('gen')
 for (part,panel),v in u.groupby(['particion','universo']):
  assert v.groupby('gen').veces.sum().reindex(t.index,fill_value=0).eq(t[part+'_'+panel]).all()
 rec=load(*(get(data,i,False) for i in [0,1,2]))
 seen=[]
 for s in range(43,63):
  groups=split(rec,'lotes',s)
  assert len(groups)==10 and sorted(i for _,j in groups for i in j)==list(range(382))
  for k,(i,j) in enumerate(groups):
   assert not set(rec['tag'][i])&set(rec['tag'][j])
   w=a[(a.seed==s)&(a.particion=='lotes')&(a.pliegue==k+1)]
   assert len(w)==10 and (w.n==len(j)).all()
   seen.append(len(j))
 print('Revisados',len(z),len(t),t.extra.sum(),t.fraccion_total.gt(.90).sum(),t.min_frac.gt(.9).sum(),t[(t.extra)&(t.fraccion_ampliado>.9)].index.tolist(),len(seen),min(seen),max(seen))
if __name__=='__main__':
 import sys
 verify(Path(sys.argv[1]),Path(sys.argv[2]))
