from mito_complejos import *
from razon_composicion import raw
from comparar_pares import frames
from functools import lru_cache
@lru_cache(None)
def later():
 v=tab('mito_enlace')
 z=v[v.new_link].sort_values('qEB').set_index('accession')
 z['once']=z.qEB.lt(.05)&z.qHC3.lt(.05)&z.unambiguous
 z['etiqueta']=z.index.map(accessions()).fillna('')
 assert z.once.sum()==11 and len(z)==58 and not z.etiqueta.eq('').any()
 return z
def direct(k):
 if k in CHI+['BA37-BA6']:return pd.read_parquet(loc_path(k))
 return frames(k)[1]
@lru_cache(None)
def prim(k):
 d,a,cc=mtissue(k)
 D0,controls=aug(k,d,a,cc)
 z,_=getgenes(k)
 q=later()
 t=direct(k).loc[d.index].reindex(columns=q.index)
 assert z.index.equals(t.index)
 f=subgroups(commoncv('nueva'))
 return D0,controls,z,t,f
def cov_report():
 rows=[]
 for k in ALL_H:
  d,c,z,t,f=prim(k)
  for ac in t:
   h=t[ac];meas=h.notna()
   rec=later().loc[ac]
   g=rec.etiqueta
   r=dict(area=k,ac=ac,gen=g,once=rec.once,filas=len(t),medidas=meas.sum(),asym=d.libre[meas].sum(),dem=meas.sum()-d.libre[meas].sum(),en_simbolo=g in z,grupo='comun' if g in f['MC'] else 'fuera')
   n0=d.libre.eq(0);n1=~n0
   r.update(prop0=meas[n0].mean(),prop1=meas[n1].mean())
   if 0<meas.sum()<len(t):
    r['fisher']=stats.fisher_exact(pd.crosstab(n1,meas).values).pvalue
   rows.append(r)
 save(rows,'puente_cobertura')
def overview(k):
 d,models,z,t,f=prim(k)
 origin=later()
 mc=set(f['MC']);ex=sorted(f['extra'])
 y={};defs={}
 ref={}
 def reg(key,lab,members,v,genes):
  m0=sorted(mc-set(genes))
  assert len(m0)>350
  mito0=z[m0].mean(axis=1)
  ref[key]=mito0
  for variant,v0 in [('tejido',v),('mito',v-mito0),('extra',v-z[ex].mean(axis=1)),('pre',v-d.c_Pre)]:
   y[key,variant]=v0
   defs[key,variant]=dict(ac=key,gen=lab,cociente=variant,once=bool(key in origin.index and origin.at[key,'once']),n_prot=len(members),n_mito=len(m0),miembros=' '.join(members) if len(members)>1 else '')
 for ac in t:
  a=origin.loc[ac];x=t[ac]
  if x.count()<14 or x.std()<1.e-9:continue
  reg(ac,a.etiqueta,[ac],x,[a.etiqueta])
  if a.etiqueta in z and not np.allclose(z[a.etiqueta],x,equal_nan=True) and a.once:
   reg(ac+'_gen',a.etiqueta+'_gen',[ac],z[a.etiqueta],[a.etiqueta])
 for name,ids in [('firma11',origin.index[origin.once]),('firma54',origin.index[origin.unambiguous]),('otros43',origin.index[origin.unambiguous&~origin.once])]:
  for scope,ss in [('local',t.columns),('comun',origin.index[origin.etiqueta.isin(mc)])]:
   g=[ac for ac in ids if ac in ss and t[ac].notna().all()]
   if len(g)>=3:
    v=t[g].mean(axis=1)
    reg(name+'_'+scope,name+'_'+scope,g,v,origin.loc[g,'etiqueta'].tolist())
  g=[ac for ac in ids if t[ac].count()>=14]
  if len(g)>=3:
   reg(name+'_con_parciales',name+'_con_parciales',g,t[g].mean(axis=1,skipna=False),origin.loc[g,'etiqueta'].tolist())
 out=[]
 groups={}
 for q,a in y.items():
  if a.count()>=12:groups.setdefault(tuple(a.dropna().index),[]).append(q)
 for sel,keys in groups.items():
  a=d.loc[list(sel)]
  if a.libre.nunique()<2 or a.libre.value_counts().min()<3:continue
  y0=pd.concat([y[i] for i in keys],axis=1).loc[a.index]
  for how in ['local','cel_sin','celula','sinapsis','amplio','amplia_cs','con_post','mediana_global','externo','externo_pre','relacion']:
   if how not in models:continue
   h=cleanfit(a,models[how],lot=k not in UW)
   if h is None:continue
   j,W,fr=h;l=j.libre.to_numpy(dtype=float)
   if min(l.sum(),len(l)-l.sum())<3:continue
   x0=y0.loc[j.index]
   assert np.isfinite(x0.values).all()
   r=run_matrix(x0.to_numpy(),l,W)
   for i,key in enumerate(keys):
    item=defs[key];ac=key[0]
    if not item['once'] and ac in origin.index and how not in ['cel_sin','local']:continue
    u=dict(area=k,modelo=how,n=len(j),n1=int(l.sum()),gl=len(j)-W.shape[1]-1,frac=fr,**item,**routine(r.iloc[i],None))
    if how in ['cel_sin','local'] and key[1]=='mito' and (item['once'] or ac.startswith('firma')):
     aa=y[key].loc[j.index]
     u.update(r_rangos=partial(aa.rank().values,l,W))
     if k=='SMTG' and how=='cel_sin':u.update(permute(aa,l,W,None,51790,29999))
     if k not in UW:
      vals=[]
      for label in j.lote.unique():
       sub=cleanfit(j[j.lote!=label],models[how],lot=True)
       if sub is None:continue
       jj,W0,_=sub
       vals.append(run_matrix(aa.loc[jj.index].to_numpy()[:,None],jj.libre.to_numpy(),W0).iloc[0].b)
      u.update(lotes=len(vals),lote_min=min(vals),lote_max=max(vals))
    out.append(u)
   if how in ['local','cel_sin','amplia_cs','externo_pre']:
    for i,kk in enumerate(keys):
     if kk[1]!='tejido':continue
     item=defs[kk]
     if not item['once'] and not kk[0].startswith('firma'):continue
     n0=ref[kk[0]].loc[j.index].values
     ww=np.c_[W,st(n0)]
     if np.linalg.matrix_rank(ww)!=ww.shape[1]:continue
     tt=np.c_[ww,l]
     if (tt*np.linalg.pinv(tt).T).sum(axis=1).max()>.995:continue
     pp=run_matrix(x0.iloc[:,[i]].values,l,ww).iloc[0]
     out.append(dict(dict(area=k,modelo=how,n=len(j),n1=int(l.sum()),gl=len(j)-ww.shape[1]-1,frac=fr,**item,**routine(pp,None)),cociente='ajusta_mito'))
 return out
def main():
 print(later()[later().once].etiqueta.to_list(),flush=True)
 cov_report();out=[]
 for k in ALL_H:
  v=overview(k);print(k,len(v),flush=True);out+=v
 t=pd.DataFrame(out)
 t['q']=bh(t.p.fillna(1))
 for (_k,_how,_scale),s in t[t.once].groupby(['area','modelo','cociente']):
  assert len(s)<=11
  t.loc[s.index,'holm11']=holm(list(s.p)+[1]*(11-len(s)))[:len(s)]
 for (_how,_scale),s in t[t.once&~t.area.eq('BA37-BA6')].groupby(['modelo','cociente']):
  t.loc[s.index,'holm88']=holm(list(s.p)+[1]*(88-len(s)))[:len(s)]
 save(t,'puente_ajustes')
 g=t[t.once&t.modelo.eq('cel_sin')&t.cociente.eq('mito')]
 print(g.pivot(index='gen',columns='area',values='cambio').round(2).to_string())
 print(report(g[g.area.eq('SMTG')],'gen n r cambio p p_perm holm11',4))
 print(report(g.nsmallest(6,'p'),'area gen n r cambio p holm11 holm88 lote_min lote_max',7))
if __name__=='__main__':main()
