from base import *
t,y,i,F,f=principal()
s,x=published('DFC','L2/3 IT')
fd=model(s,cpm(x)[:,i],short)
valid=gene_filter(x)[i]
a0=rank(t.casi.to_numpy())
pred=a0-f['h']@a0
errors=a0-pred
rng=np.random.default_rng(17122026)
N=9999
ind=np.array([rng.permutation(len(t)) for _ in range(N)])
sidx=t.set_index('id').index.get_indexer(s.id)
assert sidx.min()>=0 and np.allclose(rank(a0[sidx]),rank(s.casi))
perr=np.vstack([errors,errors[ind]])
G1=unit(f['h']@perr.T).T
G2=unit(fd['h']@rank((pred+perr)[:,sidx].T)).T
def count(a,b):
 sel=np.argpartition(np.abs(a),-50,axis=1)[:,-50:]
 test=np.take_along_axis(a,sel,axis=1)*np.take_along_axis(b,sel,axis=1)
 nv=valid[sel].sum(axis=1)
 score=((test>0)&valid[sel]).sum(axis=1)
 return np.column_stack([nv,score,score/nv])
result=np.vstack([count(G1[k:k+96]@f['G'],G2[k:k+96]@fd['G']) for k in range(0,N+1,96)])
assert result[0,0]==50 and result[0,1]==44
assert np.allclose(G1[0],f['v'])
assert np.allclose(G2[0],fd['v'])
save(pd.DataFrame(result,columns=['medidos','coinciden','fraccion']),'reutilizacion_nulo.tsv.gz')
res=[]
for j,key in enumerate(['n_medidos','n_con_signo_igual','fraccion_entre_medidos']):
 v=result[1:,j]
 res.append([key,result[0,j],*np.quantile(v,[.025,.5,.975]),(1+(v>=result[0,j]).sum())/(1+N)])
A=pd.DataFrame(res,columns=['medida','observado','nulo025','mediana_nula','nulo975','p_cola_superior'])
save(A,'reutilizacion.tsv');print(A.to_string(index=False))
