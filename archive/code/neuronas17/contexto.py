from base import *
a=read(O/'cruce_total.tsv.gz')
u=read(O/'otras_subclases.tsv.gz').pivot(index='gen',columns='subclase',values='r')
t=u.join(a.set_index('gen').r.rename('L2/3 IT'),how='right')
assert t.shape==(19366,16)
b=t.dropna()
cs=pd.DataFrame({'medibles':t.notna().sum(axis=1),'positivos':(t>0).sum(axis=1),'min_r':t.min(axis=1),'max_r':t.max(axis=1),'media_r':t.mean(axis=1)})
c=read(O/'coincidencias.tsv')
ts=[]
for pop,sel in [('todos',b),('r_mayor_igual_SLC',b[b['L2/3 IT'].abs()>=abs(b.at['SLC25A27','L2/3 IT'])])]:
 ts.append([pop,len(sel),(sel.min(axis=1)>0).sum(),(sel.max(axis=1)<0).sum(),((sel.min(axis=1)>0)|(sel.max(axis=1)<0)).sum()])
q=pd.DataFrame(ts,columns=['subgrupo','medidos_16','positivos_16','negativos_16','mismo_signo_16'])
print(q)
save(q,'signos_16.tsv')
ll=[]
for p in sorted((B/'mit/427/cognition_gpath_corrected/cogng_random_slope').glob('Exc *.csv')):
 x=pd.read_csv(p)
 assert x.coef.nunique()==1 and x.coef.iloc[0]=='cogng_random_slope'
 ll.append(x[x.gene.isin(a.gen)&~x.gene.duplicated(keep=False)][['gene','cluster_id','logFC','p_val','p_adj.glb']])
l=pd.concat(ll).rename(columns={'gene':'gen'})
assert l.cluster_id.nunique()==12
save(l[l.gen.isin(c.gen.tolist()+six)],'MIT_tres_y_seis.tsv')
agg=l.groupby('gen').agg(n_MIT=('logFC','count'),positivos_MIT=('logFC',lambda s:(s>0).sum()),p_min_MIT=('p_val','min'),q_min_MIT=('p_adj.glb','min'))
cs=cs.join(agg)
save(cs.reset_index(),'contexto.tsv.gz')
print(cs.loc[c.gen].round(5).to_string())
print('missing',a.gen.isna().sum())
res=a.merge(cs,left_on='gen',right_index=True,validate='1:1').merge(read(O/'holanda_genes.tsv.gz').drop(columns=['gen','r','puesto']),on='Ensembl',how='left',validate='1:1')
save(res,'atlas.tsv.gz')
print(res[res.gen.isin(c.gen)].gen.tolist())
