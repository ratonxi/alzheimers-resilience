from mito_cognicion import *
from hurst_recuperar import loc_path,complexes,pathnames,path_mito,ROMA
from collections import Counter
@lru_cache(None)
def abund(k,tipo):
 d,t,c=data0(k)
 if tipo!='previa' and k in CHI+['BA37-BA6']:
  q=pd.read_parquet(loc_path(k,kind='ampliada' if tipo=='ampliada' else 'original')).loc[d.index].drop(columns=['P05067','P10636'],errors='ignore').dropna(axis=1)
  q=q.loc[:,q.std()>1.e-9]
  z=q[t.columns]-t
  assert z.std(axis=1).max()<2.e-12
  if tipo!='ampliada':assert (z.values==0).all()
  t=q
 return t
def harmonize(t,names,variant='exacta'):
 m=path_mito()
 direct=pd.Series(m.index,index=m.UniProt)
 direct=direct[(~direct.index.duplicated(keep=False))&direct.index.notna()]
 ac=pd.Series(t.columns,index=t.columns)
 plain=ac.str.replace(r'-\d+$','',regex=True)
 g=plain.map(direct).fillna(names)
 if variant=='media':return genes(t,g),g
 # Para símbolos de MitoCarta preferir la única accesión canónica si está, si no, permitir el resto.
 hit=ac.map(direct).notna()
 strict=g.where(hit|~g.isin(g[hit]))
 if variant=='canonica':strict=strict.where(hit|~strict.isin(m.index))
 return genes(t,strict),strict
@lru_cache(None)
def getgenes(k,v='nueva'):
 t=abund(k,v if v in ['previa','ampliada'] else 'nueva')
 names=mapped(k,t)['completa']
 if v=='dos' and k in CHI+['BA37-BA6']:
  u=tab('huecos_proteinas').set_index('ac').reindex(t.columns)
  t=t.loc[:,u.exclusivos.ge(2)]
  names=names.loc[t.columns]
 q,g=harmonize(t,names,v)
 assert q.index.equals(t.index)
 return q,g
@lru_cache(None)
def commoncv(v):
 return sorted(set.intersection(*(set(getgenes(k,v)[0]) for k in FR+CHI+UW)))
def subgroups(gs):
 u=set(gs)-removegenes()
 mc0=set(path_mito().index)
 nt=(set(annot().index[~annot().mit])-mc0)&u
 mt=u&mc0
 r={k:set(v)&u for k,v in complexes().items()}
 v=r['V'].copy();r['V']=v-{'ATP5IF1'}
 o=set.union(*r.values());i=o-r['V']
 f={g for g in r['V'] if g.startswith('ATP5F1')}
 gg=dict(MC=mt,extra=nt,otras=mt-o-{'ATP5IF1'},resp=i,ox=o,V_con_if=v,V_min=r['V']-{'DMAC2L'},IF=v&{'ATP5IF1'},F1=f,Frest=r['V']-f,AB=f&{'ATP5F1A','ATP5F1B'})
 return r|gg
def cvscores(x,scope=None,extra=False,pan=False,atleast=1):
 t=subgroups(x.columns if scope is None else scope)
 y={};cv={}
 means={};cache={}
 def mean(s):
  a=tuple(sorted(s))
  if a not in cache:cache[a]=x[list(a)].mean(axis=1)
  return cache[a]
 def add(n,g,h=None,minimum=1,kind='grupo'):
  if len(g)<minimum or (h is not None and not len(h-g)):return
  b=len(h-g) if h is not None else 0
  cv[n]=dict(numerador=len(g),denominador=b,tipo=kind)
  y[n]=mean(g)-(mean(h-g) if h is not None else 0)
 for k in ROMA:
  g=t[k]
  add(k+'_resto',g,t['ox'],atleast)
  if extra:
   for s in ['MC','otras','extra']:add(k+'_'+s,g,t[s])
   add(k,g)
   for p in sorted(g):
    add(p+'_otros',{p},g,kind='subunidad')
    add(p+'_extra',{p},t['extra'],kind='subunidad')
    if k=='V':add(p+'_resp',{p},t['resp'],kind='subunidad')
 for a,b in [('MC','extra'),('ox','otras'),('resp','otras'),('resp','extra'),('V_min','resp'),('V_con_if','resp'),('IF','V'),('AB','resp'),('F1','Frest'),('F1','resp'),('Frest','resp')]:
  add(a+'_'+b,t[a],t[b])
 if pan:
  for name,gs in pathnames().items():
   h=set(gs)&t['MC']
   if len(h)>=3:add('M_'+name,h,t['MC'],kind='via')
 return pd.DataFrame(y),cv,t
def assess(k,v,sc,stage):
 d,x,cc=mtissue(k)
 d,c=aug(k,d,x,cc)
 z,g=getgenes(k,v)
 scope=commoncv(v) if sc=='comun' else z.columns
 y,cv,T0=cvscores(z,scope,stage,stage)
 pre=allref()['Pre']
 if len(T0['V']):
  y['V_pre']=z[sorted(T0['V'])].mean(axis=1)-d.c_Pre
  cv['V_pre']=dict(numerador=len(T0['V']),denominador=len(pre),tipo='grupo')
 weights=[dict(area=k,cobertura=sc,variante=v,grupo=h,gen=i,ac=' '.join(g.index[g==i])) for h in ROMA+['IF'] for i in sorted(T0[h])]
 rows=[]
 for how in (MODELS if stage else ['local','cel_sin']):
  if how not in c:continue
  h=cleanfit(d,c[how],lot=k not in UW)
  if h is None:continue
  j,W,fr=h;l=j.libre.to_numpy(dtype=float)
  cols=[q for q in y if how in ['local','cel_sin','amplia_cs','externo','externo_pre'] or cv[q]['tipo']=='grupo']
  Y=y.loc[j.index,cols];assert np.isfinite(Y.values).all()
  a=run_matrix(Y.values,l,W)
  for i,key in enumerate(cols):
   r=a.iloc[i]
   rr=dict(area=k,cobertura=sc,variante=v,modelo=how,senal=key,n=len(j),n1=int(l.sum()),gl=len(j)-W.shape[1]-1,frac=fr,**cv[key],**routine(r,None))
   if key.endswith('_resto') and stage and sc=='comun' and how in ['local','cel_sin']:
    rr.update(r_rangos=partial(Y[key].rank().values,l,W))
    if how=='cel_sin' and k in PRIM_H:
     lab=j.groupby('lote').indices if k not in UW else None
     rr.update(permute(Y[key],l,W,lab,71464+ALL_H.index(k),B=29999))
     if lab:
      b=[]
      for label in lab:
       u=cleanfit(j[j.lote!=label],c[how],lot=True)
       if u:
        a0,ww,_=u;b.append(run_matrix(Y.loc[a0.index,[key]].values,a0.libre,ww).iloc[0].b)
      rr.update(lotes=len(b),lote_min=min(b),lote_max=max(b))
   rows.append(rr)
 return rows,weights
def scan_cv():
 items=[];w=[]
 for v in ['previa','nueva','media','canonica','dos','ampliada']:
  s=commoncv(v)
  print(v,len(s),{k:len(i) for k,i in subgroups(s).items()},flush=True)
  for k in ALL_H:
   if v=='ampliada' and k not in CHI+['BA37-BA6']:continue
   for sc in ['comun','propia'] if v in ['nueva','previa'] else ['comun']:
    r,t=assess(k,v,sc,v=='nueva')
    w+=t;items+=r
   if v=='nueva':print(k,flush=True)
 t=pd.DataFrame(items);save(w,'cv_pesos')
 m=t.variante.eq('nueva')&t.cobertura.eq('comun')&t.area.isin(PRIM_H)&t.modelo.eq('cel_sin')
 h=m&t.senal.eq('V_resto');j=m&t.senal.str.endswith('_resto')
 for a,n in [(h,4),(j,20)]:
  assert a.sum()<=n
  t.loc[a,'holm'+str(n)]=holm(list(t[a].p)+[1.]*(n-a.sum()))[:a.sum()]
 for f in ['subunidad','via']:
  a=m&t.tipo.eq(f)
  t.loc[a,'q_familia']=bh(t[a].p.fillna(1))
 t['q']=bh(t.p.fillna(1))
 save(t,'cv_asociaciones')
 print(report(t[j],'area senal numerador denominador cambio p p_perm holm4 holm20 r mismo',5))
 print(report(t[m&t.tipo.ne('grupo')].nsmallest(8,'p'),'area senal cambio p q_familia q',7))
 return t
if __name__=='__main__':scan_cv()
