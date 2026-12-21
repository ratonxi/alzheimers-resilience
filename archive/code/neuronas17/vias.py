from base import *
from scipy import sparse
import json
t,y,i,F,f=principal()
sigs=g.gen.iloc[i].tolist()
symbols=dict(zip(sigs,range(len(i))))
Z=center(rank(F));Z/=Z.std(axis=0)
Z-=Z.mean(axis=1,keepdims=True)
members=[];meta=[];cache={}
def anade(nm,source,symbols_set,link,sm=15,lg=300,cut=.25):
 a=sorted(set(symbols_set));hit=sorted({symbols[k] for k in a if k in symbols})
 if len(hit)<sm or len(hit)>lg or len(hit)<cut*len(a):return
 key=tuple(hit)
 if key in cache:
  meta[cache[key]]['equivalentes']+='|'+nm;return
 cache[key]=len(meta);members.append(hit)
 meta.append(dict(nombre=nm,fuente=source,disponibles=len(hit),originales=len(a),url=link,equivalentes='',genes=','.join(sigs[j] for j in hit)))
for lib,src in [('c2.cp.reactome','Reactome'),('c5.go.bp','GO BP'),('h.all','Hallmark')]:
 for line in (D/f'referencia/{lib}.v2025.1.Hs.symbols.gmt').read_text(encoding='utf8').splitlines():
  nm,link,*features=line.split('\t');anade(nm,src,features,link)
idx=[j for hit in members for j in hit];idx2=[m for m,hit in enumerate(members) for j in hit]
mat=sparse.csr_matrix((np.ones(len(idx)),(idx2,idx)),shape=(len(meta),len(i)))
A=((mat@Z.T)/mat.sum(axis=1).A).T
v=model(t,A,ranks=False)
pp=perm(f)
em,adj,mx,n05=perm_test(v,pp)
a=pd.DataFrame(meta);a['r']=v['r'];a['p']=v['p'];a['q']=bh(v['p']);a['p_perm']=em;a['p_maxT']=adj
a=a.sort_values('p')
save(a,'vias.tsv.gz');save(a.drop(columns=['genes','equivalentes']).head(50),'vias_50.tsv')
summary=globalstats(v,mx,n05,'vias')
save(pd.DataFrame([summary]),'balance_vias.tsv')
print(summary)
print(a[['nombre','disponibles','r','p','q','p_maxT']].head(6).to_string(index=False))
p=read(I/'panel.tsv');known={k:{gg:1 for gg in v.preferido} for k,v in p.groupby('grupo') if k!='exploracion adicional'}
ch=read(B/'chicago/yu2020_8.tsv')
known['ocho proteínas de Yu']=dict(zip(ch.simbolo,np.sign(ch.estimacion)))
X=[];md=[]
for name,weights in known.items():
 used=[h for h in weights if h in symbols]
 if not used:continue
 X.append(np.mean([Z[:,symbols[h]]*weights[h] for h in used],axis=0))
 md.append(dict(nombre=name,disponibles=len(used),previstos=len(weights),genes=','.join(['-'*(weights[j]<0)+j for j in used]),ausentes=','.join([k for k in weights if k not in symbols])))
A=np.column_stack(X)
f2=model(t,A,ranks=False);em2,adj2,mx2,n052=perm_test(f2,pp)
b=pd.DataFrame(md);b['r']=f2['r'];b['p']=f2['p'];b['p_perm']=em2;b['p_holm']=holm(em2);b['p_maxT']=adj2
b=b.sort_values('p')
save(b,'firmas_previas.tsv');print(b[['nombre','disponibles','r','p','p_holm']].round(5).to_string(index=False))
