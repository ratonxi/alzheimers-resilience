from base import *
P=read(O/'principal.tsv',keep_default_na=False).sort_values('columna_0').reset_index(drop=True)
ids=read(O/'vias.tsv.gz').iloc[0].genes.split(',')
sel=P[(P.puesto<=50)|P.gen.isin(six+ids+read(O/'coincidencias.tsv').gen.tolist())]
z=sel.columna_0.to_numpy()
def zscore(x):
 v=rank(x);sd=v.std(axis=0)
 return center(v)/np.where(sd>0,sd,np.nan)
tables=[];summ=[];tojoin=[]
def test(reg,cell,group,t,y,cols):
 if len(t)<15:return
 keep=gene_filter(y)
 if keep.sum()<100:return
 F=cpm(y)
 ii=np.flatnonzero(g.gen.isin(ids))
 score=np.nanmean(zscore(F[:,ii]),axis=1)
 centered=score-np.nanmean(zscore(F[:,keep]),axis=1)
 x=model(t,np.stack([centered,score],axis=1),cols,ranks=False)
 fg=model(t,F[:,z],cols)
 e=sel[['gen','Ensembl','puesto','r']].copy().rename(columns={'r':'r_ref'})
 e['region']=reg;e['subclase']=cell;e['tipo']=group;e['n']=len(t);e['medible']=keep[z];e['r']=fg['r'];e['p']=fg['p']
 e.loc[~e.medible,['r','p']]=np.nan
 e['q_en_50']=np.nan
 sub=e.puesto<=50
 e.loc[sub,'q_en_50']=bh(e.loc[sub,'p'].fillna(1))
 e.loc[~e.medible,'q_en_50']=np.nan
 tables.append(e)
 summ.append(dict(region=reg,subclase=cell,tipo=group,n=len(t),gl=x['df'],fondo=keep.sum(),miembros_medibles=keep[ii].sum(),miembros_variables=int((F[:,ii].std(axis=0)>0).sum()),r_trig=x['r'][0],p_trig=x['p'][0],r_crudo=x['r'][1],p_crudo=x['p'][1],de50=int((sub&e.medible).sum()),signo_igual=int((sub&(e.r*e.r_ref>0)).sum())))
for reg,cell in [('DFC','L2/3 IT'),('HIP','Sub-CA1')]:
 t,y=published(reg,cell);test(reg,cell,'otra región',t,y,short)
print('regiones',summ,flush=True)
for nm in sorted(read(M/'cobertura.tsv').archivo.unique()):
 t,y=obs(nm)
 if len(t)<35:continue
 cl=t.clase.iloc[0];sub=t.subclase.iloc[0]
 if cl.startswith('Neuronal') and len(t)>=45 and t.nuc.median()>=500:tojoin.append(nm)
 test('MTG',sub,cl,t,y,co)
t0=pd.DataFrame(summ).sort_values(['region','tipo','subclase'])
t0['p_holm_sec']=np.nan
mask=~((t0.region=='MTG')&(t0.subclase=='L2/3 IT'))
t0.loc[mask,'p_holm_sec']=holm(t0.loc[mask,'p_trig'])
save(t0,'vias_por_tejido.tsv')
allse=pd.concat(tables,ignore_index=True);save(allse,'seleccion_por_tejido.tsv')
print(t0[['region','subclase','n','miembros_medibles','r_trig','p_trig','r_crudo','p_holm_sec']].round(4).to_string(index=False),flush=True)
print('incluidas',tojoin,flush=True)
tt={nm:obs(nm) for nm in tojoin}
common=sorted(set.intersection(*[set(t.id) for t,y in tt.values()]))
t=people.set_index('id').loc[common].reset_index()
t['UMI']=0
arrays=[]
for nm,(tb,y) in tt.items():
 row=tb.id.isin(common);y=y[row,:]
 assert tb[row].id.tolist()==common
 arrays.append(y);t['UMI']+=y.sum(axis=1)
idx=np.flatnonzero(np.logical_and.reduce([gene_filter(y) for y in arrays]))
F=np.mean([zscore(cpm(y)[:,idx]) for y in arrays],axis=0)
f=model(t,F,ranks=False)
em,adj,mx,n05=perm_test(f,perm(f))
a=g.iloc[idx].copy();a['n']=len(t);a['r']=f['r'];a['p']=f['p'];a['q']=bh(a.p);a['p_perm']=em;a['p_maxT']=adj
a=a.sort_values('p');save(a,'consenso_neuronal.tsv.gz')
stat=globalstats(f,mx,n05,'Consenso MTG')
stat['subclases']='|'.join(tojoin)
save(pd.DataFrame([stat]),'balance_consenso.tsv')
print(stat,flush=True);print(a.head(6).to_string(index=False))
