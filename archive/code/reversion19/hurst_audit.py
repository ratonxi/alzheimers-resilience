from hurst import *
from scipy.stats import spearmanr
from scipy.linalg import qr
HNR='A0A087WWT2'
def design():
 d=key_file();x,m,p=mk()
 assert x.columns.to_list()==m.par.to_list()
 x.columns=m.uniprot.to_list()
 p={k:v.rename(index=dict(zip(m.par,m.uniprot))) for k,v in p.items()}
 y=np.log2(x.where(x.gt(0)))
 use=m.loc[m.elegida,'uniprot']
 core=use[y.loc[d.uso,use].notna().all(axis=0).values]
 d['suma']=np.log2(x[core].sum(axis=1))
 d['cov']=x.notna().mean(axis=1)
 d['med']=y[core].median(axis=1)
 v=y.sub(d.med,axis=0)
 anchor=v.loc[d.ref].copy()
 anchor.index=d[d.ref].lote
 ref=anchor.loc[d.lote].copy()
 ref.index=d.index
 g=v-ref
 assert np.nanmax(abs(g.loc[d.ref].values))<1.e-14
 return d,m,p,y,v,g,core
def full_rank(z):
 # Remove redundant design columns only (never drop the exposure).
 X=np.asarray(z,float)
 u=X-X.mean(axis=0)
 if u.shape[1]==0:return np.ones((len(u),1))
 _,Rmat,ix=qr(u,mode='economic',pivoting=True)
 k=np.sum(abs(np.diag(Rmat))>1.e-7)
 keep=ix[:k]
 return np.column_stack([np.ones(len(u)),u[:,keep]])
def covars(t,features):
 cols=[]
 for a in features:
  if a in ['lote','tag','tipo','dx']:cols.append(pd.get_dummies(t[a],dtype=float))
  else:cols.append(t[[a]].astype(float))
 return full_rank(pd.concat(cols,axis=1).to_numpy()) if cols else np.ones((len(t),1))
def mix(t,g='libre',block='lote'):
 keep=t[g].groupby(t[block]).transform('nunique')>1
 return t[keep]
def signals(x,m,kind='principal'):
 u=m[m.elegida].copy()
 cover=x.notna().all(axis=0)
 out=pd.DataFrame({'NRN1':x[HNR]},index=x.index)
 out['NRN1_obs']=out.NRN1.notna().astype(float)
 used=[]
 for label,genes in REFC.items():
  values=[]
  for gene,can in zip(genes,REF_ACC[label]):
   ls=[i for i in u.loc[u.gen.eq(gene),'uniprot'].values if cover.get(i,False)]
   if can in ls and kind!='todo':ls=[can]
   elif gene=='SYN2' and kind.startswith('A0A'):ls=[kind]
   if not ls:break
   values.append(x[ls].mean(axis=1,skipna=False))
   used.extend(dict(grupo=label,gen=gene,proteina=s,definicion=kind,peso=1./(len(ls)*len(genes))) for s in ls)
  if len(values)==len(genes):
   out[label]=pd.concat(values,axis=1).mean(axis=1,skipna=False)
   out['R_'+label]=out.NRN1-out[label]
 return out.drop(columns=['NRN1_obs']),pd.DataFrame(used)
def audit():
 d,m,p,y,v,g,core=design()
 ss=[];co=[];cc=[]
 for reg in ['BA37','BA6']:
  for dx,var in [('AsymAD','delta'),('Control','control')]:
   a=d[d.zona.eq(reg)&d.dx.isin(['AD',dx])].copy()
   a['hi']=a.dx.eq(dx).astype(float)
   r=p[reg]
   for tag,xx,tt,adj in [('original',y,a,[]),('mediana',v,a,[]),('gis',g,a,[]),
     ('lote',v,mix(a,'hi'),['lote']),('lote_canal',v,mix(a,'hi'),['lote','tag'])]:
    z=xx.loc[tt.index,r.index].dropna(axis=1)
    mat=covars(tt,adj)
    b=(np.linalg.pinv(np.column_stack([mat,tt.hi.values]))[-1])@z.to_numpy()
    pub=r[var].loc[z.columns].to_numpy(dtype=float)
    assert np.isfinite(pub).all()
    top=abs(pub)>=np.percentile(abs(pub),95)
    R0=np.corrcoef(b,pub)[0,1]
    co.append(dict(region=reg,contraste=dx,modelo=tag,n=len(tt),m=z.shape[1],corr=R0,rho=stats.spearmanr(b,pub).statistic,
          acuerdo=np.mean(np.sign(b)==np.sign(pub)),n_top=top.sum(),top=np.mean(np.sign(b[top])==np.sign(pub[top])),
          escala=(b@pub)/(b@b),error=np.median(abs(pub-b))))
    co[-1]['umbral']=int(R0>.35 and co[-1]['top']>.75)
 for reg,r in p.items():
  for a,area in d[d.uso&d.zona.eq(reg)].groupby('dx'):
   k=int(area.edad.notna().sum())
   cc.append(dict(region=reg,grupo=a,n=len(area),edad_n=k,edad=area.edad.mean(),lotes=area.lote.nunique(),canales=area.tag.nunique(),
      tubo_difiere=(area.original==1).sum(),detectadas=round(area['cov'].mean()*len(m))))
 aa=pd.DataFrame(co);save(aa,'hurst_acuerdo');save(cc,'hurst_grupos')
 print(report(aa,'region contraste modelo n m corr acuerdo top escala error',3))
 for kind in ['principal','todo','A0A087X2E3','A0A087WW96']:
  q,u=signals(g.loc[d.uso],m,kind);ss.append(u)
  assert q[['NRN1','R_PRE','R_AMPA']].notna().all().all()
 save(pd.concat(ss,ignore_index=True),'hurst_entradas')
if __name__=='__main__':audit()
