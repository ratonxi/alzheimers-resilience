from estadistica import *
from programas import *
NEUR=INH+EXC
def subset(v,col='asub'):
 out=v.groupby(['id',col],observed=True).size().unstack(fill_value=0).reindex(columns=CLASSES,fill_value=0)
 out['N']=out[NEUR].sum(axis=1);out['I']=out[INH].sum(axis=1);out['T']=out[CLASSES].sum(axis=1)
 return out
def compare(d):
 vv=d[d.aok];vvv=vv[vv.rok];q1=subset(vv);q2=subset(vvv);qx=subset(d[d.rok],'rsub')
 print('denominadores',q1.N.min(),q2.N.min(),qx.N.min(),q1.Sst.min(),q1.Sst.max())
 assert len(q1)==len(q2)==len(qx)==28
 both=subset(d[d.aok|d.rok].assign(label=lambda z:z.asub.fillna(z['rsub'])),'label')
 # ANCLA: entre quienes tienen etiqueta ATAC y con exclusión de 10xATAC sin pareja
 out=[];summ=[];merged=[]
 for typ in CLASSES:
  den='N' if typ in NEUR else 'T'
  true=q1[typ];lost=true-q2[typ];other=q1[den]-true;otherlost=other-q2[den]+q2[typ]
  p1=(lost+.5)/(true+1);p0=(otherlost+.5)/(other+1)
  logOR=np.log((lost+.5)/(true-lost+.5))-np.log((otherlost+.5)/(other-otherlost+.5))
  df=pd.DataFrame({'n':true,'fuera':lost,'otros':other,'fuera_otros':otherlost,'p':lost/true,'p_otros':otherlost/other,'logor':logOR,'cambio':odds(both,typ,den)-odds(qx,typ,den),'tipo':typ})
  out.append(df.reset_index())
  mask=(true>=10)&(other>=10)
  rng=np.random.default_rng(952);l=logOR[mask].to_numpy()
  mm=rng.integers(len(l),size=(19999,len(l)))
  lo,hi=np.exp(np.quantile(l[mm].mean(1),[.025,.975]))
  pp=stats.wilcoxon(l).pvalue
  x=P.loc[df.index,'tau_MTG'].rank(pct=True)
  c=P.loc[df.index,AGE]
  summ.append([typ,den,true.sum(),lost.sum(),lost.sum()/true.sum(),otherlost.sum()/other.sum(),len(l),np.sum(l>0),np.exp(l.mean()),lo,hi,pp,pr(x,logOR,c),pr(x,df.cambio,c),df.cambio.median()])
  for label,t in [('RNA_aceptado',qx),('ATAC_aceptado',q1),('ambos',q2),('union',both)]:
   y=odds(t,typ,den);sub=y.index.intersection(ids)
   merged.append((typ,label,len(y),pr(x,y,c),len(sub),pr(P.loc[sub,'casi'],y.loc[sub],P.loc[sub,BASE]),y.median()))
 b=pd.DataFrame(summ,columns=['tipo','base','n_ancla','fuera','fraccion_fuera','fraccion_resto','personas','mayor','OR','li','ls','p','r_tau_or','r_tau_cambio','cambio_med'])
 b['q']=bh(b.p)
 save(b,'filtro_resumen');save(pd.concat(out),'filtro_donantes')
 m=pd.DataFrame(merged,columns=['tipo','filtro','n','r_tau','nc','r_casi','mediana'])
 save(m,'filtro_asociaciones')
 print(b[b.tipo.isin(['Sst','Pvalb','Vip','L2/3 IT','L4 IT'])].round(4).to_string(index=False))
 print(m[m.tipo=='Sst'].round(4).to_string(index=False))
 # ¿Qué ocurre si otras neuronas tienen una profundidad y otras condiciones técnicas parecidas?
 v=vv[vv.asub.isin(NEUR)].copy()
 for name,col,edges in [('u','n',[1000,2000,3000,4000,5000,6000,8000,10000,15000,20000,30000,50000,80000]),('p','peaks',[4000,8000,15000,25000]),('m','mito',[.002,.005,.01,.03]),('d','db',[.025,.075,.15])]:
  v[name]=np.searchsorted(edges,v[col].fillna(-1))
 v['fuera']=(~v.rok).astype(int)
 detail=[]
 for lev,group in [('persona',['id']),('UMI',['id','u']),('UMI_picos',['id','u','p']),('completo',['id','u','p','m','d'])]:
  for typ in NEUR:
   yes=v.asub.eq(typ)
   def g(q):return q.groupby(group,observed=True).fuera.agg(['sum','size'])
   z=g(v[yes]).join(g(v[~yes]),suffixes=('','0')).reset_index().dropna()
   z=z[z.size0>=3].copy()
   z['exp']=z['size']*z.sum0/z.size0
   u=z.groupby('id')[['sum','size','exp']].sum();u=u[u['size']>=10]
   dif=(u['sum']-u.exp)/u['size']
   rr=np.random.default_rng(3421);low,high=np.quantile(rr.choice(dif,(9999,len(dif))).mean(1),[.025,.975])
   detail.append([typ,lev,len(dif),u['size'].sum(),u['size'].sum()/yes.sum(),dif.mean(),low,high,(dif>0).sum(),stats.wilcoxon(dif).pvalue])
 td=pd.DataFrame(detail,columns=['tipo','ajuste','n','anclas','cobertura','dif','inf','sup','pos','p'])
 td['q']=bh(td.p);save(td,'filtro_estratos')
 print(td[td.tipo=='Sst'].round(4).to_string(index=False))
def diag(d):
 t=pd.read_parquet(DATA/'rna_orden.parquet')
 print(t.groupby(['multi','ok']).agg(n=('id','size'),g=('g','median'),umi=('n','median'),db=('db','median')))
 save(d.groupby(['aok','rok']).agg(n=('id','size'),personas=('id','nunique'),asig_a=('asub','count'),asig_r=('rsub','count'),umi=('n','median'),g=('g','median'),peaks=('peaks','median'),frag=('frag','median'),db=('db','median'),mito=('mito','median')).reset_index(),'cruce')
 save(d[d.aok].groupby(['asub','rok']).agg(n=('id','size'),personas=('id','nunique'),umi=('n','median'),peaks=('peaks','median'),mito=('mito','median'),db=('db','median')).reset_index(),'cruce_tipo')
if __name__=='__main__':
 d=pd.read_parquet(DATA/'pares_orden.parquet')
 assert ((d.aok&d.rok)&(d.asub!=d['rsub'])).sum()==0
 diag(d);compare(d)
