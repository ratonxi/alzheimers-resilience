from estadistica import *
from tejido import layers
from programas import *
NEUR=INH+EXC
def tissue():
 a=read(R/'areas_exactas.tsv').groupby(['id','layer']).area.sum()
 x=pd.read_parquet(DATA/'merfish.parquet')
 x['tipo']=x.Subclass.astype(str).replace({'Microglia-PVM':'Immune','VLMC':'VLMC & Perivascular'})
 assert x.tipo.isin(CLASSES).all()
 i=x[x.good].copy();i['layer']=i.layer.astype(str);i['Supertype']=i.Supertype.astype(str)
 assert len(i)==227042
 def details(what):
  c=i.groupby(['id','layer',what],observed=True).size().unstack(fill_value=0).loc[a.index]
  if what=='tipo':
   c['N']=c[NEUR].sum(axis=1);c['I']=c[INH].sum(axis=1);c['E']=c[EXC].sum(axis=1);c['total']=c[CLASSES].sum(axis=1)
  w=a.groupby(level=1).sum()/a.sum()
  den=c.div(a,axis=0)*1e6
  standard=den.mul(w,axis=0,level=1).groupby(level=0).sum()
  raw=c.groupby(level=0).sum()
  gross=raw.div(a.groupby(level=0).sum(),axis=0)*1e6
  return c,den,standard,gross,raw
 c,den,st,gross,raw=details('tipo')
 allc=x.groupby(['id','tipo']).size().unstack(fill_value=0);allc['N']=allc[NEUR].sum(axis=1)
 sup=details('Supertype')
 qc=i.groupby('id',observed=True)[['spots','conf']].median()
 return (c,den,st,gross,raw,allc,sup,qc)
def subsets():
 c,den,st,gross,raw,allc,sup,qc=tissue()
 nuc=odds2(mtg,NEUR,'N')
 variants={'fraccion_nuclear':nuc,'fraccion_nuclear_pareada':nuc.loc[st.index],'fraccion_tejido':odds2(allc,NEUR,'N'),'fraccion_cortes':odds2(raw,NEUR,'N'),'densidad':np.log(gross[NEUR]+.005),'densidad_capas':np.log(st[NEUR]+.005),'fraccion_capas':odds2(st,NEUR,'N'),'control_densidades':np.log(st[GLIA+['N','I','E','total']]+.005)}
 for ll in layers:
  variants[ll]=np.log(den.xs(ll,level='layer')[NEUR]+.005)
 q=pd.read_parquet(DATA/'atac_orden.parquet')
 for mode,n in [(False,'ATAC'),(True,'ATACmulti')]:
  a=q[(q.multi==mode)&q.ok&q['sub'].isin(NEUR)].groupby(['id','sub']).size().unstack(fill_value=0).reindex(columns=NEUR,fill_value=0)
  a['N']=a.sum(axis=1);variants[n]=odds2(a,NEUR,'N')
 for mode in ('10Xv3.1','10xMulti'):
  s=totals(L[(L['Brain Region']=='MTG')&(L.method==mode)])
  variants[mode]=odds2(s.reindex(columns=NEUR+['N'],fill_value=0),NEUR,'N')
 tabs=[];sen=[]
 for k,y in variants.items():
  save(y.reset_index(),'valores_'+k.replace('/','_').replace('.','_'))
  z=info(y);z['metodo']=k;tabs.append(z)
  for label,idx,co,x in [('tau_aj',y.index,AGE+Q,'tau_MTG'),('adnc',y.index,AGE,'adnc'),('tau_co',y.index,AGE+CO,'tau_MTG'),('casi',y.index.intersection(ids),BASE,'casi'),('bajo_alto',y.index[P.loc[y.index,'adnc']!=2],AGE,'adnc')]:
   if len(idx)<=len(co)+5:continue
   v=P.loc[idx,x] if x=='casi' else P.loc[idx,x].rank(pct=True)
   t=family(v,y.loc[idx],P.loc[idx,co],perm=4999)
   t['metodo']=k;t['variante']=label;sen.append(t)
 z=pd.concat(tabs)
 save(z,'anatomia')
 save(pd.concat(sen),'anatomia_sens')
 save(st.reset_index(),'densidad_media')
 save(raw.reset_index(),'conteos_cortes')
 save(den.reset_index(),'densidad_capa')
 save(qc.reset_index(),'qc_tejido')
 print('tau',z.pivot(index='tipo',columns='metodo',values='r')[['fraccion_nuclear','ATAC','fraccion_tejido','fraccion_cortes','densidad_capas','fraccion_capas']].round(2).to_string())
 print(z[z.metodo.isin(['fraccion_nuclear','ATAC','densidad_capas'])&(z.p_max<.1)][['metodo','tipo','r','p_max']].round(4).to_string(index=False))
 multiple=[]
 keys=sorted(set(sup[2].columns).intersection(L[L.Class.str.startswith('Neuronal:',na=False)].Supertype))
 lm=L[(L['Brain Region']=='MTG')&L.Class.str.startswith('Neuronal:',na=False)]
 nn=lm.groupby(['id','Supertype']).n.sum().unstack(fill_value=0)
 nn['N']=nn.sum(axis=1)
 print('supertipos comunes',len(keys),'suma',nn[keys].sum().sum(),nn.N.sum())
 assert np.array_equal(nn.N,mtg.N)
 for lab,v in [('ARN',odds2(nn,keys,'N')),('tejido',np.log(sup[2][keys]+.005)),('fraccion_tejido',odds2(sup[4].assign(N=raw.N),keys,'N'))]:
  out=info(v)
  out['metodo']=lab;out['total']=out.tipo.map(sup[4].sum());out['no_ceros']=out.tipo.map(sup[4].gt(0).sum())
  multiple.append(out)
 result=pd.concat(multiple);save(result,'supertipos')
 print('Sst',result[result.tipo.str.startswith('Sst_')].pivot(index='tipo',columns='metodo',values='r').round(3).to_string())
 print('gef',result[(result.p_max<.05)&(result.metodo=='tejido')][['tipo','r','p_max','total']].round(3).to_string(index=False))
if __name__=='__main__':subsets()
