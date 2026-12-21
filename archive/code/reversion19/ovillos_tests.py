from ovillos_fuentes import *
import itertools
from xenium_tablas import combined
@lru_cache(None)
def signs(n):
 return np.array(list(itertools.product([-1.,1.],repeat=n)))
def scalar(v):
 v=np.asarray(v,dtype=float);n=len(v)
 assert n>=3 and n<=16 and np.isfinite(v).all()
 m=v.mean();sd=v.std(ddof=1);se=sd/np.sqrt(n);d=stats.t.ppf(.975,n-1)*se
 perm=signs(n)@v/n
 p=(abs(perm)>=abs(m)-1.e-12).mean()
 l=(v.sum()-v)/(n-1)
 return dict(n=n,b=m,se=se,li=m-d,ls=m+d,med=np.median(v),sd=sd,positivos=int((v>0).sum()),negativos=int((v<0).sum()),p=p,pt=2*stats.t.sf(abs(m/se),n-1) if se else np.nan,pw=stats.wilcoxon(v).pvalue if np.any(v) else 1.,perm=len(perm),min_omite=l.min(),max_omite=l.max())
def delta(L):
 v=L.to_numpy()
 return pd.DataFrame(v[1::2]-v[::2],columns=L.columns)
def paired_cross(x):
 a=delta(x);z=a.values;n=len(z)
 m=a.mean();p=signs(n)@z/n;pv=(np.abs(p)>=abs(m.values)-1.e-12).mean(axis=0)
 sd=a.std();se=sd/np.sqrt(n)
 with np.errstate(divide='ignore',invalid='ignore'):
  val=2*stats.t.sf(abs(m/se).fillna(0.),n-1)
  t=m/se
 r=pd.DataFrame({'b':m,'se':se,'t':t,'p':pv,'pt':val,'q':bh(pv),'qt':bh(val),'med':a.median(),'positivos':(a>0).sum(axis=0),'negativos':(a<0).sum(axis=0),'media0':x.iloc[::2].mean(),'media1':x.iloc[1::2].mean()})
 r['orden']=r.b.rank(ascending=False,method='min')
 return r
def soma_views():
 a=np.load(C/'ovillos_somas.npz')
 g=pd.Index(a['genes']);keep=(~g.duplicated(keep=False))&g.notna()
 def logcpm(Y):return pd.DataFrame(np.log2(.5+1.e6*Y[:,keep]/Y.sum(axis=1,keepdims=True)),columns=g[keep])
 y=a['inicial'];x=logcpm(y)
 med=np.minimum(*[np.median(y[i::2],axis=0) for i in [0,1]])
 count=pd.Series(med[keep],index=g[keep])
 yield 'inicial',x,count
 for key in ['sin_filtro','ex','ex2','mt']:yield key,logcpm(a[key]),count
 sel=~g.str.match(r'^MT-|^RP[SL]\d|^RP(11|13|[13456])-')
 yield 'filtro_genes',pd.DataFrame(np.log2(.5+1.e6*y[:,keep]/y[:,sel].sum(axis=1,keepdims=True)),columns=g[keep]),count
 nb=a['nbin'];b=a['bins'].astype(float);m=np.repeat(np.minimum(nb[::2],nb[1::2]),2,axis=0)
 # Giving each participant's two conditions the same depth histogram, weighted by number of matching somas available.
 weighted=(b*(m/np.maximum(nb,1))[:,:,None]).sum(axis=1)
 yield 'igual_umi',logcpm(weighted),count
 c=(b/np.maximum(b.sum(axis=2,keepdims=True),1))*m[:,:,None]
 yield 'igual_umi_bin',logcpm(c.sum(axis=1)),count
 genes=count.index[count>=5]
 yield 'centro',x.sub(x[genes].median(axis=1),axis=0),count
 yield 'neuronas',x.sub(x[NEURO].mean(axis=1),axis=0),count
 yield 'por_soma',pd.DataFrame(np.log2((y[:,keep]+.5)/nb.sum(axis=1,keepdims=True)),columns=g[keep]),count
def ent_views():
 x,s=ent()
 means=x.T.groupby(s).mean().T;num=s.value_counts()
 yield 'inicial',means,num
 single=s.str.endswith('_at')&~s.str.endswith(('_x_at','_s_at','_a_at'))
 valid=~s.index.str.endswith(('_x_at','_s_at','_a_at'))
 yield 'especificas',x.T.loc[valid].groupby(s[valid]).mean().T,num
 yield 'mediana',x.T.groupby(s).median().T,num
 yield 'centro',means.sub(means.median(axis=1),axis=0),num
 refs=means.columns.intersection(NEURO)
 yield 'neuronas',means.sub(means[refs].mean(axis=1),axis=0),num
 norm=np.sort(x.values,axis=1).mean(axis=0)
 ranks=stats.rankdata(x.values,method='average',axis=1)-1
 v=np.interp(ranks,np.arange(len(norm)),norm)
 yield 'cuantiles',pd.DataFrame(v.T,index=s.index).groupby(s).mean().T,num
@lru_cache(None)
def profiles():
 return tab('xenium_base').set_index('gen')
def project(w,A):
 g=w.dropna().index.intersection(A.columns)
 z=w[g].to_numpy(dtype=float)
 v=(z-z.mean())/np.linalg.norm(z-z.mean())
 p=A[g].to_numpy()@v
 co=np.corrcoef(A[g].mean(),z)[0,1]
 r=stats.spearmanr(A[g].mean(),z).statistic
 return dict(genes=len(g),r=co,rho=r,**scalar(p))
def info(i,g,v,c,tag):
 f=scalar(v)
 effects=scale(f,delta=np.log(2.))
 return dict(serie=i,gen=g,modelo=tag,cobertura=c,**f,**effects)
def full():
 main=[];rows=[];comp=[];probes=[];geneall=[]
 profiles0=profiles()
 for k,fun in [('BA9',soma_views),('EC',ent_views)]:
  for tag,L,m in fun():
   A=delta(L);ok=m[m>=5].index if k=='BA9' else m.index
   available=A.columns.intersection(ok)
   if tag=='inicial':
    v=paired_cross(L[available])
    v['serie']=k;v['cobertura']=m
    v.to_parquet(C/('ovillos_'+k+'.parquet'))
    geneall.append(v)
   for g in TARGET:
    if g not in A:continue
    out=info(k,g,A[g].values,m[g],tag)
    rows.append(out)
    if g=='MAP1B' and tag=='inicial':main.append(out)
   for sf in ['soma','L23','placa_soma','placa_neurita','L4','L5','libre_L23','libre_L4','libre_L5','libre_L6']:
    for remove in ([False,True] if tag=='inicial' else [False]):
     w=profiles0[sf].dropna()
     if remove:w=w.drop('MAP1B',errors='ignore')
     part=project(w,A[available])
     comp.append(dict(serie=k,modelo=tag,firma=sf,sin_MAP1B=remove,principal=(tag=='inicial' and not remove and sf in ['soma','L23']),**part))
 mat,s=ent()
 for j in s.index[s.isin(TARGET)]:
  probes.append(info('EC',s[j],delta(mat[[j]])[j].values,1,j))
 av=pd.DataFrame(main)
 assert len(av)==2;av['holm']=holm(av.p)
 save(av,'ovillos_principal');save(probes,'ovillos_sondas')
 t=pd.DataFrame(rows);t['holm']=holm(t.p);t['q']=bh(t.p)
 save(t,'ovillos_senal')
 q=pd.DataFrame(comp)
 assert q.principal.sum()==4
 q['holm']=holm(q.p)
 q.loc[q.principal,'holm4']=holm(q.loc[q.principal,'p'])
 save(q,'ovillos_firma')
 a,b=geneall
 pair=a.drop(columns='serie').join(b.drop(columns='serie'),how='inner',lsuffix='_BA9',rsuffix='_EC')
 pair['coincide']=(pair.b_BA9*pair.b_EC>0)
 pair['p_replica']=np.where(pair.coincide,np.maximum(pair.p_BA9,pair.p_EC),1.)
 pair['pt_replica']=np.where(pair.coincide,np.maximum(pair.pt_BA9,pair.pt_EC),1.)
 pair['q_replica']=bh(pair.p_replica);pair['qt_replica']=bh(pair.pt_replica)
 pair['acierto_min']=np.minimum(abs(pair.t_BA9),abs(pair.t_EC))*pair.coincide
 pair=pair.sort_values('acierto_min',ascending=False).rename_axis('gen').reset_index()
 pair.to_parquet(C/'ovillos_conjunto.parquet',index=False)
 save(pair[pair.index.isin(range(150))|pair.gen.isin(TARGET)],'ovillos_candidatos')
 print(report(av,'serie gen n b cambio cambio_li cambio_ls positivos p pt pw holm',6))
 print(report(t[t.gen.eq('MAP1B')],'serie modelo n positivos cambio p pt',5))
 print(report(q[q.principal],'serie firma n genes r rho b positivos p holm4',5))
 print(len(a),len(b),len(pair),int(pair.coincide.sum()),(pair.q_replica<.05).sum(),(pair.qt_replica<.05).sum(),flush=True)
 print(report(pair.head(8),'gen b_BA9 b_EC t_BA9 t_EC p_replica',5))
if __name__=='__main__':full()
