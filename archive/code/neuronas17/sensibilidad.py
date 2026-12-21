from base import *
P=read(O/'principal.tsv',keep_default_na=False).sort_values('columna_0').reset_index(drop=True)
t,y,i,F,f=principal()
assert np.array_equal(i,P.columna_0)
tr=read(O/'vias.tsv.gz').iloc[0].genes.split(',')
lip=P.gen.isin(tr).to_numpy()
assert lip.sum()==26
Q=P[['puesto','gen','Ensembl','r']].copy()
sub=(P.puesto<=50)|P.gen.isin(six)|P.gen.isin(tr)
sub|=P.gen.isin(read(O/'coincidencias.tsv').gen)
A=read(D/'auditoria/control_donantes.tsv').set_index('id').loc[t.id].reset_index()
for c in ['pc1','pc2','grave','meses','mito_med','n_rna','umi_n']:t[c]=A[c].values
assert np.array_equal(t.nuc,A.n)
su=[];rs=[]
def block(tb,E,nm,cols=co,target='casi',raw=False,normal=True,ind=None):
 if raw:E=cpm(E)[:,i]
 feat=rank(E)
 diff=feat-feat.mean(axis=0)
 sd=diff.std(axis=0,keepdims=True)
 z=diff/np.where(sd>0,sd,np.nan)
 score0=np.nanmean(z[:,lip],axis=1);score=score0-np.nanmean(z,axis=1)
 fb=model(tb,np.column_stack([score,score0]),cols,target,ranks=False)
 fg=model(tb,feat[:,sub],cols,target,ranks=False)
 row=dict(modelo=nm,n=len(tb),gl=fb['df'],r_lipidos=fb['r'][0],p_lipidos=fb['p'][0],r_sin_centrar=fb['r'][1],p_sin_centrar=fb['p'][1])
 for k in ['FAM172A','FILIP1L','CCDC18','SST','NRN1','ME3']:
  if k in set(P.gen[sub]):row[k]=float(fg['r'][P.gen[sub].to_numpy()==k][0])
 if normal:
  su.append(row)
  Q.loc[sub,nm]=fg['r']
 else:rs.append(row)
 return fg['r']
block(t,F,'principal')
assert np.allclose(Q.loc[sub,'principal'],Q.loc[sub,'r'])
for nm,cols in [('copatologias',co+['late','lewy','microinfartos']),('supertipos',co+['pc1','pc2']),('NeuN',co+['neun']),('APOE4',co+['APOE4']),('duracion',co+['anos_visitas']),('simple',short),('PMI',co+['pmi']),('meses_a_muerte',co+['meses']),('calidad_adicional',co+['umi_n','mito_med']),('ajuste_ampliado',co+['late','lewy','microinfartos','pc1','pc2'])]:
 block(t,F,nm,cols)
block(t,F,'memoria',target='memoria')
for nm,si in [('profundidad_RIN',(t.nuc>=100)&(t.rin>=6)),('sin_graves',t.grave==0),('sin_fallo_RNA',t.n_rna==0)]:
 block(t[si],F[si],nm)
v,m=obs(ok=True)
block(v,m,'sin_alertas',raw=True)
v,m=published('MTG','L2/3 IT')
block(v,m,'ambos_metodos',co+['mixta'],raw=True)
# Factores de tamaño por mediana de la razón respecto a la media geométrica de cada gen no nulo.
keep=y.min(axis=0)>0
lg=np.log(y[:,keep]);factor=np.median(np.exp(lg-lg.mean(axis=0)),axis=1)
block(t,y[:,i]/factor[:,None],'mediana_cocientes')
L=[]
for k in range(len(t)):
 si=np.arange(len(t))!=k
 L.append(block(t[si],F[si],t.id[k],normal=False))
Q.loc[sub,'min_sin_uno']=np.nanmin(L,axis=0)
Q.loc[sub,'max_sin_uno']=np.nanmax(L,axis=0)
Z=center(rank(F));Z/=Z.std(axis=0)
Z-=Z.mean(axis=1,keepdims=True)
scan=[]
for k in np.flatnonzero(lip):
 sel=lip.copy();sel[k]=False
 r=model(t,Z[:,sel].mean(axis=1,keepdims=True),ranks=False)['r'][0]
 scan.append((P.gen[k],r))
score=Z[:,lip].mean(axis=1)
save(pd.DataFrame(scan,columns=['gen_retirado','r_resto']),'lipidos_quitar_gen.tsv')
save(pd.DataFrame(rs),'quitar_persona.tsv')
tab=pd.DataFrame(su);save(tab,'comprobaciones.tsv')
save(Q[sub].sort_values('puesto'),'sensibilidad_genes.tsv')
print(tab[['modelo','n','r_lipidos','p_lipidos','r_sin_centrar','FAM172A','FILIP1L','CCDC18']].round(4).to_string(index=False))
print('sin persona',min(u['r_lipidos'] for u in rs),max(u['r_lipidos'] for u in rs),'sin gen',min(u[1] for u in scan),max(u[1] for u in scan))
print('individuales negativos',int((P.r[lip]<0).sum()))
# Asociación de los residuos de los componentes del índice con la pendiente para inspeccionar la escala.
tab2=pd.DataFrame(dict(id=t.id,adnc=t.adnc,casi=t.casi,nucleos=t.nuc,grave=t.grave,puntaje=score,residuo_via=f['h']@score,residuo_casi=f['h']@rank(t.casi.to_numpy())))
save(tab2,'residuos_via.tsv')
print('componentes',tab2.groupby('adnc')[['puntaje','casi']].mean())
