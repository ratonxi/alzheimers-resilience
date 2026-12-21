from base import *
sp=totals(C)
df=C[C['Layer annotation'].isin(['L1','L2/3','L4','L5','L6'])]
sp_sel=totals(df)
lib=L[L['Brain Region']=='MTG']
x3=totals(lib[lib.method=='10Xv3.1'])
mu=totals(lib[lib.method=='10xMulti'])
print('Neuronales/ensayo',[(len(s),s.N.min(),s.N.median(),s.N.sum()) for s in [mtg,sp,sp_sel,x3,mu]])
out=[]
for k,ss in {**T,'MERFISH':sp,'capa asignada':sp_sel,'10Xv3.1':x3,'10xMulti':mu}.items():
 y=P.loc[S]
 for label,a in [('presente',y.index.isin(ss.index)),('ausente',~y.index.isin(ss.index))]:
  z=y[a];c=ss.reindex(z.index)
  out.append([k,label,len(ss) if label=='presente' else len(P)-len(ss),len(z),int(c.N.ge(1000).sum()),*(z[j].mean() for j in ['edad','casi','adnc','demencia','late','lewy','microinfartos','tau_MTG','rin']),z.late.ge(2).sum(),z.lewy.eq(1).sum(),z.microinfartos.gt(0).sum(),int(z[['late','lewy','microinfartos']].isna().any(axis=1).sum()),prt(odds(mtg),z.index) if len(z)>=20 else np.nan])
cov=pd.DataFrame(out,columns=['fuente','grupo','de84','de49','min1000','edad','casi','adnc','demencia','late','lewy','microinfartos','tau','rin','n_late2','n_lewy','n_micro','n_sin_dato','r_Sst_MTG'])
save(cov,'cobertura')
print(cov[cov.fuente.isin(['MTG','DFC','HIP','MERFISH','10xMulti'])][['fuente','grupo','de84','de49','min1000','casi','demencia','n_late2','n_lewy','n_micro','n_sin_dato','r_Sst_MTG']].round(3).to_string(index=False))
pairs=[]
for nm,u,v in [('nucleos_cortes',mtg,sp),('nucleos_capa',mtg,sp_sel),('10X_cortes',x3,sp),('10X_multiome',x3,mu),('temporal_frontal',mtg,T['DFC'])]:
 for m,sel in [('todos',P.index),('elegibles',S),('min1000',P.index.intersection(u[u.N>=1000].index).intersection(v[v.N>=1000].index))]:
  keep=sel.intersection(u.index).intersection(v.index)
  for typ in ['Sst','Pvalb','Vip']:
   for den in ['N','I']:
    a=odds(u,typ,den)[keep];b=odds(v,typ,den)[keep]
    assert len(keep)>5
    pairs.append([nm,m,typ,den,len(keep),*boot_rho(a,b),*np.exp(np.quantile(b-a,[.1,.5,.9])),*np.quantile(u.loc[keep,typ]/u.loc[keep,den],[.5]),*np.quantile(v.loc[keep,typ]/v.loc[keep,den],[.5]),(u.loc[keep,typ]<10).sum(),(v.loc[keep,typ]<10).sum()])
c=pd.DataFrame(pairs,columns=['par','muestra','tipo','denominador','n','rho','inf','sup','razon_p10','razon_med','razon_p90','frac_A','frac_B','menos10_A','menos10_B'])
save(c,'pares')
print(c[(c.tipo=='Sst')&(c.denominador=='N')].round(3).to_string(index=False))
q=read(O/'seleccion_MTG.tsv').pivot_table(index='id',columns=['Used in analysis','identidad'],values='n',aggfunc='sum',fill_value=0)
assert len(q)==84 and (q[True].Sst==mtg.Sst).all() and (q[True].otra_neurona+mtg.Sst==mtg.N).all()
A=mtg.copy();A['Sst']+=q[False].Sst;A['N']+=q[False].Sst+q[False].otra_neurona
u=q[False].sin_clase/q.sum(axis=1)
r=odds(mtg)
out=[]
for grp,idx in [('elegibles',S),('min1000',ids)]:
 co=base+['pmi','ph','rin']
 for feat,val in [('Sst_final',r),('Sst_con_descartados_clasificados',odds(A)),('fraccion_sin_clase',u),('log_neuronas',np.log(mtg.N)),('Sst_10X',odds(x3))]:
  z=val.loc[idx]
  out.append([grp,feat,len(idx),prt(val,idx),prt(val,idx,co),stats.spearmanr(z,r[idx]).statistic,*np.quantile(z,[.1,.5,.9])])
 out.append([grp,'Sst_ajustando_fraccion_sin_clase',len(idx),partial(P.loc[idx,'casi'],r[idx],np.c_[P.loc[idx,base],u[idx]]),partial(P.loc[idx,'casi'],r[idx],np.c_[P.loc[idx,co],u[idx]]),np.nan,np.nan,np.nan,np.nan])
s=pd.DataFrame(out,columns=['grupo','variable','n','r_parcial','r_ajuste_tecnico','rho_con_Sst','p10','p50','p90']);save(s,'descarte')
print(s.round(4).to_string(index=False))
print('sin clase MTG',q[False].sin_clase.sum(),q[False].sum().sum(),q.sum().sum())
groups=pd.qcut(r[ids],3,labels=['bajo','medio','alto'])
g=[]
for name,idx in groups.groupby(groups,observed=True).groups.items():
 tt=mtg.loc[idx]
 frac=np.median(tt.Sst/tt.N)
 g.append([name,len(idx),frac,frac/(1-frac),u[idx].median(),P.loc[idx,'demencia'].sum()])
g=pd.DataFrame(g,columns=['tercio','n','fraccion_Sst','razon','fraccion_sin_clase','demencia'])
print(g.to_string(index=False));print('OR alto/bajo',g.razon.iloc[2]/g.razon.iloc[0]);save(g,'tercios')
