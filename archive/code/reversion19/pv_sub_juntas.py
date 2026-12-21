from pv_sub_lcm import *
PRIM=['accion','salud_6','accion_ortogonal','lista45','G','S','V','VGF_ref','RPH3A_pre','GABA_ref']
def pairs(db):
 d=[];groups=[];ids=[];info=[]
 for call,X,labels,n,allset in observations(db):
  if call['clase']!='Neuron'or call['prueba']!='P_D':continue
  assert n*2==len(X)
  v=X.iloc[:n].reset_index(drop=True)-X.iloc[n:].reset_index(drop=True)
  d.append(v)
  ss=labels.iloc[:n].reset_index(drop=True)
  assert (ss.Age.values==labels.iloc[n:].Age.values).all()
  assert (ss.id.values==labels.iloc[n:].id.values).all()
  group=call['modelo']+'_'+str(call['mes'])
  label=[group+'_'+str(it)for it in ss.id];ids+=label
  groups+=[group]*n
  info.append(ss)
 assert len(ids)==len(set(ids))==17
 assert len(set(groups))==4
 return pd.concat(d,ignore_index=True),np.array(groups),pd.concat(info,ignore_index=True)
def signs(n=17):
 return 1.-2.*((np.arange(1<<n)[:,None]>>np.arange(n)[None,:])&1)
def flips(A,sg,projection=False):
 # Estadístico estandarizado por la raíz de la suma de cuadrados no centrados.
 Q=A.to_numpy()
 assert np.isfinite(Q).all()
 den=np.linalg.norm(Q,axis=0)
 s=(sg@Q)/den
 t=np.max(np.abs(s),axis=1)
 ans=[]
 for i,n in enumerate(A):
  y=Q[:,i]
  p=float((np.abs(s[:,i])>=abs(s[0,i])-1.e-10).mean())
  m=float((t>=abs(s[0,i])-1e-10).mean())
  ans.append(dict(perfil=n,n=len(y),neg=int(np.sum(y<0)),pos=int(np.sum(y>0)),media=y.mean(),mediana=np.median(y),escalar=abs(s[0,i]),p=p,maximo=m,intercambios=int(round(p*len(s)))))
 return pd.DataFrame(ans),t
def secondary(db):
 x,d=db['Neuron']
 q=CalamineWorkbook.from_path(str(lcm_path(Path('fuentes'),'Neuron'))).get_sheet_by_index(0).to_python()
 t=pd.DataFrame(q[3:],columns=q[2])
 # Se había exigido un símbolo inequívoco y único. Esta lectura alternativa agrega isoformas de un gen.
 acc=t['PG.ProteinAccessions'].str.split(';').str[0].str.split('-').str[0]
 ok=t.apply(lambda r:set(str(r['PG.Genes']).strip(';').split(';'))=={str(r.Gene)},axis=1)
 q=t.loc[ok,x.index].apply(pd.to_numeric,errors='coerce')
 q.index=t.loc[ok,'Gene'].str.upper()
 # Para APP y APOE distinguir las entradas de ratón de las entradas humanas de la tabla.
 q=q.loc[(~q.index.isin(['APP','APOE']))|acc[ok].isin(['P12023','P08226']).to_numpy()]
 combined=q.groupby(level=0).median().T
 s=combined.columns.intersection(x.columns);assert np.allclose(x[s],combined[s],equal_nan=True)
 base=t.loc[ok&~t['PG.ProteinAccessions'].str.contains('-'),x.index].apply(pd.to_numeric,errors='coerce')
 base.index=t.loc[base.index,'Gene'].str.upper()
 return {'agrega_isoformas':{'Neuron':(combined,d)},'sin_sufijo':{'Neuron':(base.groupby(level=0).median().T,d)}}
def stats_for(D,groups,g,refs,tag):
 out=[];sub=[];weights=[];contributors=[];mouse=[]
 ix=g.index.intersection(D.dropna(axis=1).columns)
 sg=signs(len(D));n=len(D)
 assert len(D)==17
 grp=pd.get_dummies(groups,dtype=float);grp=grp/grp.sum()
 for mode in ['directa','sin_APP_APOE','sin_extremos']+list(refs):
  if mode!='directa' and tag!='estricto':continue
  subg,w=weights_block(g.loc[ix],mode,refs)
  if w is None:continue
  dx=D[w.index].to_numpy()
  val=pd.DataFrame(dx@w.to_numpy(),columns=w.columns)
  v=val.accion.to_numpy();a=val.salud_6.to_numpy()
  pred=float(v@a/(a@a))
  # La regresión sin término constante a nivel de diferencias pasa por el origen.
  # El coeficiente es invariante al cambiar conjuntamente el signo de las dos medidas de cada par.
  val['residuo_muestras']=v-a*pred
  if tag=='estricto'and mode=='directa':
   for which in ['par','perm','omite']:
    f=val.loc[:,val.columns.str.startswith(which)]
    m=f.mean().values
    mouse.append(dict(tipo=which,n=len(m),menor=m.min(),mayor=m.max(),negativos=int((m<0).sum()),p=np.mean(abs(m)>=abs(v.mean())-1.e-10)if which=='perm'else np.nan))
   for name in ['accion','salud_6','accion_ortogonal','lista45']:
    effect=dx.mean(axis=0)
    # Aportación invariante al desplazamiento de las cantidades de cada columna.
    c=(effect-effect.mean())*w[name].values
    assert np.isclose(c.sum(),val[name].mean())
    rr=pd.DataFrame(dict(perfil=name,gen=w.index,peso=w[name].values,delta=effect,aporte=c))
    for k,data in refs.items():
     rep=data.dropna()
     rr[k]=rr.gen.map(rep.idxmax(axis=1))
    contributors.append(rr)
  cols=[k for k in val if not k.startswith(('par','perm','omite'))]
  val=val[cols]
  primary=val.columns.intersection(PRIM)
  for key,wt in [('ratones',np.ones(n)),('subgrupos',grp.mean(axis=1).values*n)]:
   table,tm=flips(val.mul(wt,axis=0),sg)
   tabp,ts=flips(val[primary].mul(wt,axis=0),sg)
   for t in table.itertuples():
    name=t.perfil;y=val[name].values
    mean=t.media
    if key=='subgrupos':assert np.isclose(mean,(grp.T@y).mean())
    neg=int((y<0).sum())
    loo=(sum(y*wt)-y*wt)/(sum(wt)-wt)
    other=np.array([np.average(y[groups!=k],weights=wt[groups!=k])for k in grp])
    rec={k:v for k,v in t._asdict().items()if k!='Index'}
    rec.update(variante=tag,metodo=mode,unidad=key,genes=len(dx.T),coef_ajuste=pred if name=='residuo_muestras'else np.nan,uno_min=loo.min(),uno_max=loo.max(),grupo_min=other.min(),grupo_max=other.max())
    if name in primary:
     z=tabp.loc[tabp.perfil==name].iloc[0]
     rec['max_observables']=z['maximo']
     rec['holm10']=float(holm(np.r_[tabp.p.to_numpy(),np.ones(10-len(tabp))])[list(primary).index(name)])
    if name in PRIM[4:]+['SLC32_GAD','SST_ref','GAD2_GAD1','procesa_ref']:rec['pct']=100*np.expm1(mean*np.log(2))
    out.append(rec)
  for name in val:
   for label in grp:
    part=val[name][groups==label].to_numpy()
    sub.append(dict(variante=tag,metodo=mode,perfil=name,grupo=label,n=len(part),neg=int((part<0).sum()),media=part.mean(),mediana=np.median(part)))
 return pd.DataFrame(out),pd.DataFrame(sub),pd.concat(contributors,ignore_index=True)if contributors else None,pd.DataFrame(mouse)
def global_screen(D,g):
 # Todos los genes completos sin distinción previa de dirección, con referencia común por muestra.
 # Usar el centro de todas las proteínas comunes al análisis de los 17 pares.
 cols=D.dropna(axis=1).columns
 mat=D[cols].values;sg=signs()
 t=mat-np.median(mat,axis=1,keepdims=True)
 val=np.linalg.norm(t,axis=0)
 assert val.min()>0
 z=t.sum(axis=0)/val
 hits=np.zeros(len(cols),int);mx=np.ones(len(sg))*-1
 for j in range(0,len(sg),768):
  q=np.abs(sg[j:j+768]@t/val)
  hits+=(q>=(abs(z)-1e-10)).sum(axis=0)
  mx[j:j+len(q)]=q.max(axis=1)
 r=np.sort(mx)
 pv=hits/len(sg)
 pm=(len(sg)-np.searchsorted(r,abs(z)-1.e-10))/len(sg)
 assert (pm>=pv).all()
 raw=t.mean(axis=0)
 return pd.DataFrame(dict(gen=cols,b=raw,cambio=100*np.expm1(raw*np.log(2)),neg=np.sum(t<0,axis=0),p=pv,q=fdr(pv),pmax=pm,en_subiculo=cols.isin(g.index)))
def main(path):
 db,control,refs=bases(path)
 d,o,c,raw=read();idx,x=clean(d);g=profile(idx,x,o)
 alltests=[];groups=[];orig=[]
 for tag,q in [('estricto',db)]+list(secondary(db).items()):
  D,group,ss=pairs(q)
  if tag=='estricto':
   large=global_screen(D,g);large.to_csv('res/pv_sub_union_genes.tsv',index=False,sep='\t',lineterminator='\n',float_format='%.12g')
   print('pantalla',len(large),int((large.pmax<.05).sum()),int((large.q<.05).sum()),flush=True)
  df,parts,contri,mouse=stats_for(D,group,g,refs,tag)
  alltests.append(df);groups.append(parts)
  if contri is not None:orig.append(contri)
  if len(mouse):mouse.to_csv('res/pv_sub_union_pares.tsv',index=False,sep='\t',lineterminator='\n',float_format='%.12g')
  q=df.query("metodo=='directa' and unidad=='ratones'")
  print(tag,flush=True)
  print(q[q.perfil.isin(PRIM+['residuo_muestras'])][['perfil','neg','media','p','max_observables','holm10','genes']].round(6).to_string(index=False),flush=True)
 for k,tab in dict(total=alltests,grupos=groups,contribucion=orig).items():
  pd.concat(tab,ignore_index=True).to_csv('res/pv_sub_union_'+k+'.tsv',sep='\t',index=False,lineterminator='\n',float_format='%.12g')
if __name__=='__main__':main(Path(sys.argv[1]))
