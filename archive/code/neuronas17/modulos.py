from base import *
prot=read(B/'ndan/tablas/S19_ROSMAP_DLPFC.tsv')
assert len(prot)==329 and prot['Sample ID'].is_unique
prot=prot[prot.Group.isin(['AsymAD','ADD'])].copy()
prot['edad5']=(pd.to_numeric(prot.Age.replace({'90+':'90','>=90':'90'})).clip(upper=90)//5).astype(int)
keys=['Braak','CERAD','Gender','edad5']
prot=prot[prot.groupby(keys).Group.transform('nunique')==2].copy().reset_index(drop=True)
prot['strata']=prot.groupby(keys).ngroup()
cl=prot.Group.eq('AsymAD').astype(float).to_numpy()
assert len(prot)==195 and cl.sum()==64 and prot.strata.nunique()==22
slots=[x.index.to_numpy() for _,x in prot.groupby('strata')]
assert sum(min(cl[a].sum(),len(a)-cl[a].sum()) for a in slots)==57
H=np.eye(len(prot))
for a in slots:H[np.ix_(a,a)]-=1/len(a)
N=9999
rng=np.random.default_rng(20261217)
C=np.tile(cl,(N,1))
for a in slots:C[:,a]=rng.permuted(C[:,a],axis=1)
assert all((C[:,a].sum(axis=1)==cl[a].sum()).all() for a in slots)
cols=[k for k in prot if k.startswith('ME')]
assert len(cols)==9 and prot[cols].notna().all().all()
R=unit(H@rank(prot[cols].to_numpy()))
rr=unit(H@cl)@R
pn=(1+np.sum(abs(unit(H@C.T).T@R)>=np.abs(rr)-1e-12,axis=0))/(N+1)
t,y,i,F,f=principal()
mapping=read(D/'chicago/huang_modulos.tsv')
assert mapping.gen.str.upper().is_unique
sym=g.gen.iloc[i].str.upper().to_numpy()
Z=unit(center(rank(F)))
Z-=Z.mean(axis=1,keepdims=True)
sigs=[];desc=[]
for col in cols:
 ms=mapping[mapping.modulo==col].gen.str.upper().to_list()
 take=np.isin(sym,ms)
 sigs.append(Z[:,take].mean(axis=1))
 desc.append((col,len(ms),take.sum()))
u=model(t,np.column_stack(sigs),ranks=False)
pp=perm_test(u,perm(f))[0]
a=pd.DataFrame(desc,columns=['modulo','genes_mapeados','genes_Seattle'])
a['r_Seattle']=u['r'];a['p_Seattle']=pp;a['Holm_Seattle']=holm(pp)
a['r_Chicago']=rr;a['p_Chicago']=pn;a['Holm_Chicago']=holm(pn)
a['p_conjunta_max']=np.maximum(pp,pn)
a['Holm_conjunta']=holm(a.p_conjunta_max.to_numpy())
a['cobertura']=np.where(a.genes_Seattle<15,'escasa',np.where(a.modulo=='ME0','sin asignar','analizable'))
save(a,'modulos.tsv');print(a[['modulo','genes_Seattle','r_Seattle','p_Seattle','Holm_Seattle','r_Chicago','p_Chicago','Holm_Chicago','Holm_conjunta']].round(5).to_string(index=False))
save(prot.groupby(keys+['Group']).size().unstack().reset_index(),'modulos_estratos.tsv')
