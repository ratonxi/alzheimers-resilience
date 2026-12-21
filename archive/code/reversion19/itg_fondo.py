from itg_local import *
CORE=['edad','mujer','lpmi']
def measured():
 d,a,b,ann,_=inputs()
 d=d.copy();d['lpmi']=np.log(d.pmi)
 v=pd.read_parquet(C/'itg_senales.parquet')
 assert len(v)==len(d)+d.alta.sum()
 assert not v.isna().any().any()
 return d,*split(d,v)
def group_fit(df,z,x,cc):
 A=df[[x]+cc].dropna()
 k=A.index
 if len(k)<len(cc)+14:return None
 X=matrix(A,cc);w=A[x]
 if np.linalg.matrix_rank(np.c_[X,w])!=X.shape[1]+1:return None
 W=np.c_[X,w]
 if (W*np.linalg.pinv(W).T).sum(1).max()>.995:return None
 y=z.loc[k].copy()
 y=y.loc[:,y.std()>1.e-10]
 r=run_matrix(y,w,X)
 r['senal']=y.columns
 r['n1']=int(w.sum()) if x in ['dem','mci'] else np.nan
 r['cambio']=100*np.expm1(r.b*np.log(2));r['cambio_li']=100*np.expm1(r.li*np.log(2));r['cambio_ls']=100*np.expm1(r.ls*np.log(2))
 r['info_x']=np.linalg.norm(w-X@np.linalg.pinv(X)@w)**2/(len(w)*w.var(ddof=0))
 return r
def contrasts():
 d,a,b,h=measured()
 rows=[];ranges=[]
 for source,t in [('plaquita',a),('vecina',b),('gradiente',h)]:
  z=d.loc[t.index].copy()
  for k in ['mielina','Oli','PRE','mediana','neurofil','calidad','APP','MAPT','matriz','neu','traza','PLD3','ATG9A']:
   if k in t:z[k]=t[k]
  for g,s,key in [('AD_MCI',['AD','MCI'],'dem'),('MCI_C',['MCI','Control'],'mci'),('AD_C',['AD','Control'],'dem')]:
   u=z[z.dx.isin(s)]
   if len(u.dx.unique())<2:continue
   for k in ['placas','braak','B','C','caa','edad','pmi']:
    lo=u.groupby('dx')[k].min().max();hi=u.groupby('dx')[k].max().min()
    ix=u[k].between(lo,hi)
    ranges.append(dict(espacio=source,contraste=g,variable=k,minimo_comun=lo,maximo_comun=hi,
      grupo0=u[key].eq(0).sum(),grupo1=u[key].eq(1).sum(),dentro0=(ix&u[key].eq(0)).sum(),dentro1=(ix&u[key].eq(1)).sum()))
   cov=CORE+['map','placas']
   for tag,adj in [('sin',[]),('basico',CORE),('origen',CORE+['map']),('placas',cov),
      ('tecnica',cov+['calidad','mediana']),('mielina',cov+['mielina']),('neurona',cov+['neu']),
      ('amiloide',cov+['APP']),('lesion',cov+['APP','MAPT']),('caa',cov+['caa']),('cuerpo',cov+['traza']),
      ('celulas',cov+['Oli','neu']),('residuo',cov+['PRE'])]:
    y=t.drop(columns=t.columns.intersection(adj))
    if 'PRE' in adj:y=y.loc[:,~y.columns.str.startswith('R_')]
    r=group_fit(u,y,key,adj)
    if r is None:continue
    for v in ['R_flip','lib_flip']:
     if v in r.senal.values:
      chk=regress(u.assign(resultado=t[v]),key,'resultado',adj)
      assert np.isclose(chk['p'],r.set_index('senal').at[v,'p'])
    r['espacio']=source;r['contraste']=g;r['modelo']=tag
    rows.append(r)
 return pd.concat(rows,ignore_index=True),pd.DataFrame(ranges)
def check():
 z=tab('itg_local')
 f,s=contrasts()
 keys=['TMEM30A','ATP8A1','PLD3','R_flip','lin_flip','lib_flip','flip','PRE','liberacion','R_liberacion','APP','MAPT','VGF','traza','directo','fondo','mielina','neu','neurofil','razon_flip']
 for q in KEYS_ITG:
  v=z[(z.senal==q)&(z.contraste=='AD-MCI')].iloc[0]
  r=f.query("espacio=='gradiente' and contraste=='AD_MCI' and modelo=='sin' and senal==@q").iloc[0]
  assert np.allclose([v.b,v.p],[r.b,r.p])
 save(s,'itg_solape')
 save(f[f.senal.isin(keys)],'itg_fondo')
 f.to_parquet(C/'itg_fondo.parquet',index=False)
 print(report(f.query("senal in ['R_flip','lib_flip'] and modelo in ['sin','placas']"),'espacio contraste modelo senal n cambio cambio_li cambio_ls p',4))
 print(f[f.senal.isin(keys)&f.modelo.eq('basico')].pivot(index='senal',columns=['espacio','contraste'],values='cambio').round(2).to_string())
 print(report(s.query("espacio=='gradiente'"),'variable minimo_comun maximo_comun dentro0 dentro1',2))
if __name__=='__main__':check()
