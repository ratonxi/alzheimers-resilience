from r6_largas import *
import itertools as it
@lru_cache(None)
def prep():
 u,y,g=arrays_long()
 t=y.groupby(g).sum()
 frac=y.div(t.loc[g].set_axis(y.index).replace(0,np.nan))
 ann=supp(11863200,0,8,2).set_index('gene_id')
 ann2=supp(11863200,0,9,2).set_index('transcript_id')
 assert ann.index.is_unique and ann2.index.is_unique
 return u,y,g,frac,t,ann,ann2
def validation():
 u,y,g,frac,t,ann,ann2=prep()
 out=[]
 for a,z,cl in [(ann,t,'gen'),(ann2,y,'transcrito')]:
  h=a.index.intersection(z.index)
  vv=z.loc[h].round()
  b=vv[(vv>0).all(axis=1)]
  size=(b.div(np.exp(np.log(b).mean(axis=1)),axis=0)).median()
  norm=vv.div(size,axis=1)
  d=np.log2((norm.loc[:,u.ad.eq(1)].mean(axis=1)+.5)/(norm.loc[:,u.ad.eq(0)].mean(axis=1)+.5))
  r=stats.spearmanr(d,a.loc[h,'log2FoldChange']).statistic
  mid=stats.spearmanr(norm.mean(axis=1),a.loc[h,'baseMean']).statistic
  assert r<-.99 and mid>.99  # la tabla equivale a control menos AD, a diferencia del sentido de este reanalisis
  out.append(dict(nivel=cl,n=len(h),r_direccion=r,r_media=mid,r_lect=stats.spearmanr(u.mapq,u.lect).statistic))
 print(pd.DataFrame(out).round(5));save(pd.DataFrame(out),'r6_largas_control')
def grid(u,by=None):
 z=np.zeros((924,12))
 for j,k in enumerate(combinations(range(12),6)):z[j,list(k)]=1
 if by is not None:z=z[(z@u[by].values)==(u.ad.values@u[by].values)]
 assert np.any((z==u.ad.values).all(1))
 return (z*2-1)/6
def stat(x,u,by=None,rs=False):
 # x filas de transcritos. Enumerar 924 repartos o 400 repartos equilibrados por sexo.
 if rs:x=x.rank(axis=1)
 y=x.to_numpy(float)
 sign=grid(u,by)
 obs=(u.ad.to_numpy()*2-1)/6
 b=y@obs
 p=[]
 for i in range(0,len(y),750):
  d=y[i:i+750]@sign.T
  p.extend((np.abs(d)>=abs(b[i:i+750,None])-1.e-10).mean(axis=1))
 return b,np.array(p)
def tests():
 u,y,g,frac,t,ann,a2=prep()
 rho=u.corr('spearman')
 print('correlaciones',rho.ad[['rin','long','n50','edad','pmi','lect']].round(2).to_dict())
 eligible=(t.min(axis=1)>=10)
 res=[]
 for low in [1,5,10]:
  ok=(y>=low).sum(axis=1)>=6
  sub=ok&eligible.reindex(g).to_numpy()&(ok.groupby(g).transform('sum')>=2)
  x=frac.loc[sub]*100
  assert np.isfinite(x).all().all()
  delta,p=stat(x,u)
  rb,rp=stat(x,u,rs=True)
  ff=pd.DataFrame(dict(transcrito=x.index,ensembl=g[sub].values,p=p,q=bh(p),b=delta,p_r=rp,q_r=bh(rp),rango=pd.Series(p).rank(method='min').astype(int),genes=g[sub].nunique(),total=len(x),corte=low))
  ff['nombre']=ann.gene_name.reindex(ff.ensembl).values
  res.append(ff)
  print(low,len(x),ff.genes.iat[0],(ff.q<.05).sum(),flush=True)
 f=pd.concat(res,ignore_index=True);save(f,'r6_largas_busqueda')
 print(f[(f.nombre.isin(['RSRP1','LONP1']))&f.corte.eq(5)][['nombre','transcrito','b','p','p_r','rango','q']].round(5).to_string(index=False))
 return f
def bodies(f):
 u,y,g,frac,t,ann,a2=prep()
 use=g.index[g.isin(POOL.values())].intersection(a2.index).union(pd.Index(FIX))
 use=use.union(g.index[g.isin(POOL.values())&(y.ge(5).sum(axis=1)>=6)])
 use=use.intersection(y.index)
 x=frac.loc[use]*100
 direct=x.index.isin(FIX)
 z=pd.DataFrame(dict(transcrito=x.index,nombre=ann.gene_name.reindex(g.loc[x.index]).values,ad=x.loc[:,u.ad.eq(1)].mean(axis=1),control=x.loc[:,u.ad.eq(0)].mean(axis=1),minimo=y.loc[x.index].min(axis=1),media=y.loc[x.index].mean(axis=1),n5=y.loc[x.index].ge(5).sum(axis=1)))
 for tag,term,rank in [('','',False),('_sexo','sexo',False),('_rango','',True)]:
  b,p=stat(x,u,term or None,rank)
  z['b'+tag]=b;z['p'+tag]=p
  z.loc[direct,'holm4'+tag]=holm(np.r_[p[direct],np.ones(4-direct.sum())])[:direct.sum()]
 z['q_amplia']=f[f.corte.eq(5)].set_index('transcrito').q.reindex(z.index)
 z['publicado_control_vs_ad']=a2.log2FoldChange.reindex(z.index)
 z['publicado_q']=a2.padj.reindex(z.index)
 ss=[]
 for key,vals in x.iterrows():
  for cc in [[],['sexo'],['rin'],['edad'],['pmi'],['long'],['n50'],['lect'],['sexo','rin','long'],['sexo','rin','n50']]:
   w=regress(u.assign(y=vals),'ad','y',cc)
   ss.append(dict(nombre=z.loc[key,'nombre'],transcrito=key,ajuste='+'.join(cc)or'base',**w))
 main=pd.DataFrame(ss)
 ah=main.query('ajuste=="base"').set_index('transcrito')
 z=z.join(ah[['omite_min','omite_max','li','ls']])
 save(z.reset_index(drop=True),'r6_largas_fracciones');save(main,'r6_largas_ajuste')
 print(z.loc[z.index.isin(FIX),'control ad b p holm4 p_rango p_sexo omite_min omite_max media n5'.split()].round(4).to_string(),flush=True)
 info=[]
 for group,li in [('publicados',g.index.intersection(a2.index)[g.loc[g.index.intersection(a2.index)].eq(POOL['RSRP1'])]),('cuatro',pd.Index(FIX)),('abundantes',g.index[(g==POOL['RSRP1'])&(y.ge(5).sum(axis=1)>=6)])]:
  sub=y.loc[li]
  w=(sub/sub.sum())*100
  b,p=stat(w,u)
  for j,key in enumerate(li):info.append(dict(transcrito=key,grupo=group,n=len(li),b=b[j],p=p[j]))
 sy=np.log2((y.loc[FIX[1:]]+.5).div(y.loc[FIX[0]]+.5,axis=1))
 b,p=stat(sy,u)
 for j,key in enumerate(sy.index):info.append(dict(transcrito=key,grupo='log2_vs_201',n=2,b=b[j],p=p[j]))
 save(pd.DataFrame(info),'r6_largas_denominador')
if __name__=='__main__':validation();f=tests();bodies(f)
