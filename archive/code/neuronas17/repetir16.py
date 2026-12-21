from base import *
a=read(O/'atlas.tsv.gz')
u=a[(a.p6<.05)&(a.p37<.05)&(a.d6*a.d37>0)].copy()
t,y,i,F,f=principal()
k=pd.Index(i).get_indexer(u.columna_0)
assert k.min()>=0 and len(k)==264
a0=rank(t.casi.to_numpy())
pred=a0-f['h']@a0
errors=a0-pred
rng=np.random.default_rng(17122026)
N=9999
ind=np.array([rng.permutation(len(t)) for _ in range(N)])
perr=np.vstack([errors,errors[ind]])
G1=unit(f['h']@perr.T).T
assert np.allclose(G1[1:],perm(f))
cut=stats.t.isf(.025,f['df'])
cut=cut/np.sqrt(cut**2+f['df'])
sgn=np.sign(u.d6.to_numpy())
matches=(G1@f['G'][:,k])*sgn>cut
keep=matches.copy()
assert set(u.gen[matches[0]])==set(read(O/'coincidencias.tsv').gen)
q=read(O/'cobertura_neuronal.tsv')
files=q.archivo[q.estado=='secundario']
assert len(files)==15
for key in files:
 s,x=obs(key)
 cols=u.columna_0.to_numpy()
 m=gene_filter(x)[cols]
 fd=model(s,cpm(x)[:,cols[m]])
 si=t.set_index('id').index.get_indexer(s.id)
 assert si.min()>=0
 G2=unit(fd['h']@rank((pred+perr)[:,si].T)).T
 assert np.allclose(G2[0],fd['v'])
 keep[:,~m]=False
 keep[:,m]&=(G2@fd['G'])*sgn[m]>0
out=pd.DataFrame({'coinciden':matches.sum(axis=1),'tambien_en_16':keep.sum(axis=1)})
assert (out.iloc[0]==3).all()
save(out,'signos_16_nulo.tsv.gz')
o=out.iloc[1:]
r=[]
for typ,G in [('global',o),('si_coinciden_tres',o[o.coinciden==3])]:
 y=G.tambien_en_16
 r.append([typ,len(y),*np.quantile(y,[.025,.5,.975]),(y>=3).sum(),((y>=3).sum()+1)/(len(y)+1)])
res=pd.DataFrame(r,columns=['criterio','nulo_n','nulo025','mediana','nulo975','al_menos_3','p_cola'])
print(res.to_string(index=False))
save(res,'signos_16_control.tsv')
