from base import *
from holanda.contraste import meta, counts
from itertools import product,combinations
m=read(meta).set_index('count_column')
data=read(counts,index_col=0)
assert data.shape==(60675,35) and data.index.is_unique and set(data.columns)==set(m.index)
m=m.loc[data.columns];m=m.loc[m.condition.isin(['Resilient','AD'])]
y=(m.condition=='Resilient').to_numpy(float)
C=np.column_stack([np.ones(len(m)),m.sex=='M',m.batch=='B'])
X=np.column_stack([C,y])
opts=[list(combinations(u,int(y[u].sum()))) for u in m.groupby(['sex','batch']).indices.values()]
sel=np.array([sum(labels,()) for labels in product(*opts)])
assert sel.shape==(31500,11)
A=np.zeros((len(sel),len(m)))
A[np.arange(len(sel))[:,None],sel]=1
assert np.allclose(A@C,y@C)
h=np.eye(len(y))-C@np.linalg.pinv(C)
Y0=(h@y)/(y@h@y)
H=(A@h)/(y@h@y)
x=data[m.index].to_numpy(float).T
xf=cpm(x);rc=rank(xf);sd=rc.std(axis=0)
ok=gene_filter(x)&(sd>0)
f=read(O/'cruce_total.tsv.gz')
z=f[f.Ensembl.isin(data.index[ok])][['gen','Ensembl','puesto','r']].copy()
ii=data.index.get_indexer(z.Ensembl)
assert (ii>=0).all() and len(y)==23
G=(rc[:,ii]-rc[:,ii].mean(axis=0))/sd[ii]
b=Y0@G
bb=np.linalg.lstsq(X,G,rcond=None)[0]
assert np.allclose(b,bb[-1,:])
se=np.sqrt(np.square(G-X@bb).sum(axis=0)/19*np.linalg.inv(X.T@X)[-1,-1])
pp=np.concatenate([(np.abs(H@G[:,j:j+256])>=abs(b[j:j+256])-1e-12).mean(axis=0) for j in range(0,len(ii),256)])
z['beta_NL']=b;d=se*stats.t.ppf(.975,19)
z['inf_NL']=b-d;z['sup_NL']=b+d
z['p_NL']=pp;z['q_NL']=bh(pp)
save(z,'holanda_genes.tsv.gz')
t=read(O/'coincidencias.tsv')[['gen','Ensembl']].merge(z,on=['gen','Ensembl'],how='left')
t['Holm_tres_NL']=holm(t.p_NL.fillna(1))
save(t,'holanda_tres.tsv')
print(len(z),z.q_NL.min(),(z.q_NL<=.05).sum(),z[(z.q_NL<=.05)&(z.r*z.beta_NL>0)].shape)
print(t.to_string(index=False))
print(z[z.gen.isin(six)].round(3).to_string(index=False))
print(read(O/'sensibilidad_genes.tsv').query('gen in @t.gen')[['gen','principal','copatologias','supertipos','ajuste_ampliado','memoria','min_sin_uno','max_sin_uno']].round(4).to_string(index=False))
print(read(O/'seleccion_por_tejido.tsv').query('gen in @t.gen and region!="MTG"')[['gen','region','n','r','p']])
