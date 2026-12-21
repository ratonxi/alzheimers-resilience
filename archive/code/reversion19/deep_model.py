from paired_published import *
def dataset(i):
 d,x,u=computed(i)
 def retrieve(g,canon=None):
  idx=u.index[u.gen.eq(g)]
  if i==2:
   valid=idx[x[idx].notna().all(axis=0)]
   if len(valid):idx=valid
   pick=idx[u.loc[idx,'uniprot'].eq(canon)]
   if len(pick):idx=pick
  if len(idx)==0:return None
  return x[idx].mean(axis=1,skipna=False),idx
 sel=[];cols=[]
 for name in ['NRN1','VGF','NPTX2','GATM','CD47','SNAP25','SYP','NRGN']:
  v=retrieve(name,{'NRN1':'A0A087WWT2','SYP':'P08247','SNAP25':'P60880'}.get(name))
  if v is not None:d[name]=v[0]
 for key,genes in REFC.items():
  values=[]
  for g,can in zip(genes,REF_ACC[key]):
   v=retrieve(g,can)
   if v is None:break
   values.append(v[0])
   sel.extend(dict(tabla=i,panel=key,gen=g,registro=u.at[t,'nombre'],peso=1/(len(v[1])*len(genes)),disp=x[t].count()) for t in v[1])
  if len(values)<len(genes):continue
  d[key]=pd.concat(values,axis=1).mean(axis=1,skipna=False)
  d['R_'+key]=d.NRN1-d[key]
  cols.append(key)
 assert 'PRE' in cols
 return d,x,u,sel,cols
def lots(df,g,blocked=True):
 t=df[df.dx.isin(['AD',g])].copy()
 t['libre']=t.dx.eq(g).astype(float)
 return mix(t) if blocked else t
def jack_block(t,adj,y):
 v=[]
 for q in t.lote.unique():
  u=t[t.lote.ne(q)]
  z=fit_block(u,adj,[y],lot=True)
  if z:v.append(z[0]['b'])
 if len(v)!=t.lote.nunique() or len(v)<4:return {}
 n=len(v);se=np.sqrt(((v-np.mean(v))**2).sum()*(n-1)/n)
 return dict(n_lotes=n,min_lote=min(v),max_lote=max(v),se_lote=se)
def fit_grid(t,tag,g,i,cohort,cols):
 lo=(tag=='lote')
 s=lots(t,g,lo)
 rows=[]
 def one(y,name,adj):
  uu=s.dropna(subset=[y]+adj)
  z=fit_block(uu,adj,[y],lot=lo)
  if not z:return
  q=z[0];q['senal']=name
  info={}
  if name in ['R_PRE','NRN1','A_PRE','PRE'] and lo:info=jack_block(mix(uu),adj,y)
  rows.append(dict(tabla=i,cohorte=cohort,contraste=g,ajuste=tag,**q,**info))
 for col in ['NRN1','VGF','NPTX2','GATM','CD47','SNAP25','SYP','NRGN']:
  if col in t:one(col,col,[])
 for label in cols:
  one(label,label,[])
  one('R_'+label,'R_'+label,[])
  one('NRN1','A_'+label,[label])
 return rows
def deep_scan(t,x,u,kind,cohort,g):
 # protein. Keep complete data over all mixed batches in each cohort.
 z=lots(t,g,True)
 data=x.loc[z.index].dropna(axis=1)
 rows=[]
 for mode in ['tejido','resta','ajusta']:
  adj=['PRE'] if mode=='ajusta' else []
  _,X,_=cleanfit(z,adj,'libre',True)
  Y=data
  if mode!='tejido':Y=Y.loc[:,~u.loc[Y.columns].gen.isin(REFC['PRE'])]
  if mode=='resta':Y=Y.sub(z.PRE,axis=0)
  rr=run_matrix(Y.to_numpy(),z.libre,X)
  rr['registro']=u.loc[Y.columns].nombre.values
  rr['gen']=u.loc[Y.columns].gen.values
  rr['uniprot']=u.loc[Y.columns].uniprot.values
  rr['cohorte']=cohort;rr['modo']=mode;rr['contraste']=g
  rr['m']=len(rr);rr['puesto']=stats.rankdata(-rr.r,method='min')
  rr['lugar_p']=stats.rankdata(rr.p,method='min')
  rr['q']=bh(rr.p)
  rows.append(rr)
 return rows
def bounds(t):
 # Cauchy-Schwarz bound without individual pairing, nominal 95% normal intervals conditional on supplied normalization.
 a=t.loc[t.tabla.eq(2)&t.cohorte.eq('rosmap')&t.ajuste.eq('lote')].copy()
 b=t[t.tabla.eq(19)]
 rows=[]
 for x in a.itertuples():
  sub=b[b.senal.eq(x.senal)&b.contraste.eq(x.contraste)]
  if not len(sub):continue
  y=sub.iloc[0];v=x.b-y.b
  for tag,se in [('hc3',x.se),('lote',x.se_lote)]:
   if not np.isfinite(se):continue
   maxse=se+y.se
   df=min(x.n_lotes-1 if tag=='lote' else x.n-x.lotes-2,y.n-3)
   delta=stats.t.ppf(.975,df)*maxse
   rows.append(dict(senal=x.senal,contraste=x.contraste,se_prot=tag,proteina=x.b,arn=y.b,dif=v,
          maxse=maxse,df=df,li=v-delta,ls=v+delta,p_peor=2*stats.t.sf(abs(v/maxse),df)))
 return pd.DataFrame(rows)
def main():
 rows=[];about=[];big=[]
 for i in [2,19]:
  d,x,u,meta,labels=dataset(i);about+=meta
  for cohort,t in d.groupby('estudio'):
   for g in ['AsymAD','Control']:
    for tag in ['simple','lote'] if i==2 else ['simple']:
     rows+=fit_grid(t,tag,g,i,cohort,labels)
    if i==2:big+=deep_scan(t,x,u,i,cohort,g)
  if i==2:
   for g in ['AsymAD','Control']:
    for tag in ['simple','lote']:rows+=fit_grid(d,tag,g,i,'pooled',labels)
 v=pd.DataFrame(rows);t=pd.concat(big,ignore_index=True);b=bounds(v)
 t.to_parquet(C/'deep_scan.parquet',index=False)
 for r in t[t.gen.eq('NRN1')].itertuples():
  name={'tejido':'NRN1','resta':'R_PRE','ajusta':'A_PRE'}[r.modo]
  pred=v[v.senal.eq(name)&v.cohorte.eq(r.cohorte)&v.contraste.eq(r.contraste)&v.ajuste.eq('lote')].iloc[0]
  assert np.allclose([pred.b,pred.se,pred.p],[r.b,r.se,r.p])
 for data,n in [(about,'referencias'),(v,'anatomia'),(b,'cotas'),(t[t.gen.isin(LITERATURE)|(t.puesto<=10)],'seleccion')]:
  save(data,'deep_'+n)
 print(report(v.query("senal in ['NRN1','R_PRE','PRE','A_PRE'] and contraste=='AsymAD' and cohorte!='pooled' and (tabla==19 or ajuste=='lote')"),'tabla cohorte senal n n1 lotes cambio cambio_li cambio_ls p r',5))
 print(report(t[t.gen.eq('NRN1')&t.contraste.eq('AsymAD')],'cohorte modo m puesto lugar_p q',7))
 print(report(b.query("senal in ['R_PRE','NRN1'] and contraste=='AsymAD'"),'senal se_prot dif li ls p_peor',5))
if __name__=='__main__':main()
