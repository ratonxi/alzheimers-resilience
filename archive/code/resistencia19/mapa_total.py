from mapa_local import *
def sheet(j):
 t=nbb(j)
 df=t.iloc[5:160].copy()
 df.columns=['gene']+t.iloc[1,1:].tolist()
 df=df.set_index('gene').astype(float)
 assert set(df.index)==set(aggs().index)
 return df
def bysection():
 z=aggs().T
 y=nbb(12).iloc[2:15,:8].set_index('A').loc[z.index,['D','E','F','G']].rename(columns={'D':'braak','E':'edad','F':'sexo','G':'pmi'})
 y['sexo']=(y.sexo=='F').astype(int);y=y.astype(float)
 assert z.GAD2.sum()>z.GAD1.sum()
 scales={'tabla23':np.ones(len(z)),'panel':z.sum(axis=1),'GAD2':z.GAD2,'GAD':z.GAD2+z.GAD1}
 out=[]
 for method,scale in scales.items():
  g=z.div(scale,axis=0);g=g.loc[:,g.nunique()>1]
  for ctrl,v in [('sin',[]),('edad_sexo',['edad','sexo'])]:
   fam=family(y.braak.rank(),g.rank(),y[v],49999,854)
   fam['metodo']=method;fam['control']=ctrl
   fam['orden_menor']=fam.r.rank(method='min').astype(int)
   fam['genes']=len(g.columns)
   for label,x in [('bajo',y.braak<2),('medio',y.braak.between(2,4)),('alto',y.braak>4)]:
    fam[label]=g.loc[x].median().loc[fam.tipo].to_numpy();fam['n_'+label]=x.sum()
   out.append(fam)
 a=pd.concat(out);a['q_total']=bh(a.p_perm)
 save(a,'nl_total')
 print(a[a.tipo=='SST'][['metodo','control','n','r','inf','sup','p_perm','q','p_max','orden_menor','genes','bajo','alto','min_sin','max_sin']].round(5).to_string(index=False),flush=True)
def bins():
 out=[]
 for j in [19,20,24]:
  z=sheet(j).T
  print('hoja',j,z.shape, np.quantile(z.sum(1),[0,.25,.5,.75,1]))
  group=z.index.to_series().str[6:];z.index=z.index.str[:5]
  for key in group.unique()[1:]:
   a=z[group.to_numpy()==key];b=z[group.to_numpy()=='0']
   assert a.index.equals(b.index)
   for what in ['original','panel','GAD']:
    if what=='original':x=a;y=b
    elif what=='panel':x=a.div(a.sum(1),axis=0);y=b.div(b.sum(1),axis=0)
    else:x=a.div(a.GAD1+a.GAD2,axis=0);y=b.div(b.GAD1+b.GAD2,axis=0)
    for k in ['SST','PVALB','VIP','NPY','GAD1','GAD2']:
     dif=(x[k]-y[k]).replace([np.inf,-np.inf],np.nan)
     good=dif.notna()
     out.append([j,key,what,k,len(a),good.sum(),(a[k]==0).sum(),float(x[k][good].mean()),float(y[k][good].mean()),*paired(dif)])
 a=pd.DataFrame(out,columns=['hoja','zona','escala','gen','total','usados','ceros','exp','ref','n','menor','dif','inf','sup','mediana','p'])
 a['q']=bh(a.p)
 save(a,'nl_publicadas')
 print(a[a.gen=='SST'][['hoja','zona','escala','usados','ceros','exp','ref','menor','dif','p']].round(5).to_string(index=False))
if __name__=='__main__':bysection();bins()
