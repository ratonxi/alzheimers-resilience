from ovillos_anatomia import *
from gvd_cotas import one
def getsource():
 m,rm,_=specs();a,b,c,d=ind(m)
 e=rm['mediana']
 genes=e.loc[np.r_[a,b,c,d]].dropna(axis=1).columns
 g=e[genes].copy()
 x,y=part0()[0]['AD']
 z=(x-y).dropna(axis=1)
 return z,g,(a,b,c,d)
def gfit(w,t,idx):
 sel,v=weights(w,t.columns)
 f=t[sel].to_numpy()@v
 a,b,c,d=idx
 y=(t.iloc[a][sel].mean()+t.iloc[c][sel].mean()-t.iloc[b][sel].mean()-t.iloc[d][sel].mean())/2
 e=one(*[f[i] for i in idx])
 return e|dict(genes=len(sel),r=w[sel].corr(y),rho=w[sel].corr(y,method='spearman'))
def baselines(z,g,idx):
 x=gr();sas=[];sbg=[];refs0=swide();others=[]
 for nm in STRUCT+['Pur_RIPA','Pur_buffer','Humano_raw','Pur_Betz','soma_rna','soma_ribo','SO','SR','SLM','ab_2017','ab_2025']:
  w=x[nm].dropna()
  v,info=proj(z,w)
  sas.append(dict(ref=nm,**scalar(v),**info))
  q=gfit(w,g,idx)
  sbg.append(dict(ref=nm,**q))
  for (te,mo),wc in refs0.items():others.append(dict(ref=nm,tejido=te,modelo=mo,**co(w,wc)))
 a,b=pd.DataFrame(sas),pd.DataFrame(sbg)
 for t,col in [(a,'p'),(b,'p_signo_max')]:
  first=t.ref.isin(STRUCT)
  assert first.sum()==4
  t.loc[first,'holm4']=holm(t.loc[first,col])
  t['holm']=holm(t[col])
 save(a,'hipo_estructura');save(b,'gvd_estructura');save(others,'weiner_estructura')
 return a,b,pd.DataFrame(others)
def rtrim(mat,tags,nonlin=False):
 raw=mat[tags].to_numpy(dtype=float)
 if nonlin:raw=np.c_[raw,raw**2,raw**3]
 W=np.c_[np.ones(len(mat)),st(raw)]
 return W,np.linalg.pinv(W)
def resid(w,x,c,cols,how):
 g=w.index.intersection(x.columns);h=c[cols].reindex(g).dropna()
 g=h.index;u=w[g].to_numpy(dtype=float);y=x[g].to_numpy(dtype=float).T
 if how=='rangos':
  u=stats.rankdata(u);y=stats.rankdata(y,axis=0);h=h.rank()
 if how!='antes':
  W,K=rtrim(h,cols,how=='cubico')
  u2=u-W@(K@u);y2=y-W@(K@y)
  q=sum(u2**2)/sum((u-u.mean())**2)
  sy=((y2.mean(axis=1)**2).sum()/((y.mean(axis=1)-y.mean())**2).sum())
 else:u2=u;y2=y;q=1.;sy=1.
 return pd.Series(u2,index=g),pd.DataFrame(y2.T,columns=g),q,sy
def evaluate(z,g,idx):
 h=gr()
 cols0={'SP':['SP'],'Rata':['Rata'],'Soma':['Soma'],'Humano':['Humano'],'3ref':STRUCT[:3],'4ref':STRUCT,'completo':STRUCT[:3]+['SO','SR','SLM','ab_2017','ab_2025'],'hum2':['Pur_buffer'],'SP_rata':['SP','Rata']}
 wave=refs()|{k:v for k,v in sigsets().items() if k in ['BA9','EC','L5','L23','soma','placa_neurita']}
 wg=wave|{'hipocampo_AD':z.mean(axis=0)}
 rows=[];cross=[];gs=[]
 gp=g.loc[np.concatenate(idx)].mean()
 for adj,cols in cols0.items():
  for tag,w in wg.items():
   for how in (['antes','lineal','cubico','rangos'] if adj in ['SP','3ref','4ref'] else ['antes','lineal']):
    if tag!='hipocampo_AD':
     w1,xx1,q,sy=resid(w,z,h,cols,how)
     v,info=proj(xx1,w1);s=scalar(v)
     rows.append(dict(firma=tag,ajuste=adj,modelo=how,var_firma=q,var_muestra=sy,**info,**s))
    if how in ['antes','lineal'] and adj in ['SP','3ref','4ref']:
     w1,xx1,q,sy=resid(w,g,h,cols,how)
     gs.append(dict(firma=tag,ajuste=adj,modelo=how,var_firma=q,**gfit(w1,xx1,idx)))
  if adj in ['SP','3ref','4ref']:
   for tag,cmp in itertools.combinations(wg.keys(),2):
    if (tag not in list(refs()) and cmp!='hipocampo_AD'):continue
    for how in ['antes','lineal']:
     w1,xx1,q,sy=resid(wg[tag],wg[cmp].to_frame().T,h,cols,how)
     cross.append(dict(firma=tag,otra=cmp,ajuste=adj,modelo=how,**co(w1,xx1.iloc[0])))
 a,b,x=pd.DataFrame(rows),pd.DataFrame(gs),pd.DataFrame(cross)
 a['q_expl']=bh(a.p);b['q_expl']=bh(b.p_signo_max)
 save(a,'hipo_anatomia');save(b,'gvd_anatomia');save(x,'hipo_entre_estudios')
 return a,b,x
def run():
 z,g,idx=getsource()
 a,b,u=baselines(z,g,idx)
 print(report(a.iloc[:4],'ref genes r rho b positivos p holm4'))
 print(report(b.iloc[:4],'ref genes r rho b_min b_max p_signo_max holm4'))
 print(report(u[u.ref.isin(STRUCT)&u.modelo.eq('Original')],'tejido ref genes r rho'))
 a,b,x=evaluate(z,g,idx)
 print(report(a[a.firma.isin(['BA9','EC','soma','L5'])&a.ajuste.isin(['SP','3ref'])&a.modelo.isin(['antes','lineal'])],'firma ajuste modelo genes var_firma var_muestra r positivos p'))
 print(report(b[b.firma.str.contains('Original|hipocampo')&b.ajuste.eq('3ref')],'firma ajuste modelo genes r p_signo_max'))
if __name__=='__main__':run()
