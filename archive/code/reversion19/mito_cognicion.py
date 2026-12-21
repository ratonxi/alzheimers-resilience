from membrana_cultivos import *
from razon_composicion import allref,raw,signals,covariates,FR,CHI,UW
from gvd_cognicion import accessions,partial
from functools import lru_cache
POSTGEN='DLG4 HOMER1 CAMK2A GRIA1 GRIA2 GRIN1 DLG2 SHANK1 SHANK2 SHANK3'.split()
BAN=['APP','MAPT','MDK','SMOC1','SQSTM1','VGF','SCG2','NRN1']
CEL=['Neuro','Astro','Oligo','Micro','Vaso','Pre','Post']
def removegenes():
 refs=set(i for k in CEL for i in REFS[k])
 return set(accessions().reindex(list(refs)).dropna())|set(POSTGEN+BAN)
@lru_cache(None)
def mtissue(k):
 d,t,c=data0(k)
 x=genes(t,mapped(k,t)['completa'])
 assert np.isfinite(x.values).all() and d.index.equals(x.index)
 return d,x,c
@lru_cache(None)
def in_all():
 names=[]
 for k in FR+CHI+UW:
  x=mtissue(k)[1]
  names.append(set(x.columns))
 return sorted(set.intersection(*names)&set(annot().index))
@lru_cache(None)
def common_ann():
 p=annot().loc[in_all()].copy()
 p['excluir']=p.index.isin(removegenes())
 return p
def grouptags(p):
 c=cultures()['todos']
 spread=c.max()/c.min()
 cv=np.log2(c).std()
 base=p.loc[~p.index.isin(removegenes())].index
 m=p.mc&~p.index.isin(removegenes())
 n=~p.mc&~p.mit&~p.index.isin(removegenes())
 nm=~p.neuronal&~p.syn_plus&~p['4glia']
 refs=p.index[n]
 cut=cv.reindex(refs).quantile(.25)
 x0=cv.reindex(p.index).le(cut)
 r={'mc':m,'otra':n,'central':m&p.mit,'no_up':m&~p.mit,'up':p.mit&~p.index.isin(removegenes()),'otra_mc':~p.mc&~p.index.isin(removegenes()),
 'mc_neutro':m&nm,'otra_neutro':n&nm,'mc_noox':m&~p.oxidativa,'mc_noslc':m&~p.slc25,
 'mc_ox':m&p.oxidativa,'mc_slc':m&p.slc25,'mc_suave':m&x0,'otra_suave':n&x0,
 'cit':n&p.cyt,'nuc':n&p.nuc,'rbp':n&p.rbp_plus,'ret':n&p.er,'sin':n&p.syn_plus,'neurona':n&p.neuronal,'glia':n&p['4glia'],'pm':n&p.pm,
 'mit_tm':m&p.tm,'no_tm':n&p.tm,'mit_sol':m&~p.tm,'no_sol':n&~p.tm,'mt_mat':m&p.mcMatrix,'mt_int':m&p.mcMIM,'mt_ext':m&p.mcMOM,
 'CI':m&p.index.str.startswith('NDUF'),'ATP5':m&p.atp5,'TCA':m&p.tca,'mit_ribo':m&p.mito_rib,
 'resto':~p.mit&~p.index.isin(removegenes()),'up_ns':p.mit&~p.slc25&~p.index.isin(removegenes())}
 return {k:p.index[v] for k,v in r.items() if v.sum()>=3}
def compare(x,p):
 groups=grouptags(p)
 y={};cv={}
 def add(tag,a,b=None):
  if a not in groups or b and b not in groups:return
  g=groups[a]
  w=x[g].mean(axis=1)
  if b:
   t=groups[b].difference(g,sort=False)
   if len(t)<3:return
   w=w-x[t].mean(axis=1)
  y[tag]=w
  cv[tag]=dict(numerador=len(g),denominador=len(t) if b else 0)
 for f in groups:add(f,f)
 add('mc_ref','mc','otra')
 for a,b in [('up_ns','resto'),('central','otra'),('mc_neutro','otra_neutro'),('mt_mat','mt_int'),('mt_int','mt_ext'),('mit_tm','no_tm'),('mit_sol','no_sol'),
   ('mc_suave','otra_suave'),('mc_ox','otra'),('mc_noox','otra'),('mc_noslc','otra')]:add(a+'_'+b,a,b)
 for key in ['no_up','mc_ox','mc_slc','mit_tm','mt_mat','mt_int','mt_ext','CI','ATP5','TCA','mit_ribo']:add(key+'_m',key,'mc')
 for key in ['cit','nuc','rbp','ret','sin','neurona','glia','pm','otra_suave','otra_neutro']:add('mc_'+key,'mc',key)
 u=groups['mc'];v=groups['otra']
 for name,fn in [('med',lambda X:X.median(axis=1)),('rango',lambda X:X.mean(axis=1))]:
  t=x if name=='med' else x[p.index].rank(axis=1,pct=True)
  y['mc_'+name]=fn(t[u])-fn(t[v]);cv['mc_'+name]=dict(numerador=len(u),denominador=len(v))
 r,n=mt_scores(x[p.index],False)
 z=pd.DataFrame(y)
 overlap=sorted(set(z)&set(r))
 if overlap:
  r=r.rename(columns={t:'estructura_'+t for t in overlap})
  n={('estructura_'+t if t in overlap else t):v for t,v in n.items()}
 assert not set(z)&set(r)
 cv.update(n)
 return pd.concat([z,r],axis=1),cv
def aug(k,d,x,cc):
 d=d.copy();c=dict(cc)
 ps=sorted(set(in_all())&set(POSTGEN))
 if len(ps)>=2:
  d['post10']=x[ps].mean(axis=1);c['con_post']=c['cel_sin']+['post10']
 use=[t for t in c['cel_sin'] if t.startswith('c_')]
 # Marcadores comunes centrados entre sí permiten extraer cantidades relativas y descartan nivel global.
 for t in use:d['z_'+t]=d[t]-d[use].mean(axis=1)
 c['relacion']=c['local']+['z_'+t for t in use[:-1]]
 c['amplia_cs']=c['amplio']+use
 d['media0']=x[in_all()].mean(axis=1);d['disp0']=x[in_all()].std(axis=1)
 c['mediana_global']=c['cel_sin']+['media0','disp0']
 # Controles de los cinco tipos celulares sin proteínas mitocondriales ni las usadas en los marcadores.
 ann=common_ann()
 ex=cultures()['todos']
 g=ann.index[~ann.mc&~ann.mit&~ann.excluir].intersection(ex.columns)
 r=np.log2(ex[g]);v=r.sub(r.mean(),axis=1)
 for nm in TYPES:
  w=v.loc[nm]
  pick=w.nlargest(24).index
  others=w.nsmallest(24).index
  d['ce_'+nm]=x[pick].mean(axis=1)-x[others].mean(axis=1)
 c['externo']=c['local']+['ce_'+nm for nm in TYPES]
 c['externo_pre']=c['externo']+['c_Pre']
 return d,c
MODELS=['local','cel_sin','celula','sinapsis','balance','amplio','amplia_cs','con_post','mediana_global','relacion','externo','externo_pre','mito','todo']
MAIN=['mc_ref','mc_CI','mc_ox_m','CI_m','mt_mat_mt_int','tmem','dint']
def scan():
 ann=common_ann()
 pg=grouptags(ann)
 print('Interseccion',len(in_all()),{k:len(v) for k,v in pg.items() if k in ['mc','otra','CI','ATP5','TCA','mit_tm','mc_slc']},set(in_all())&set(POSTGEN),flush=True)
 lines=[dict(panel=p,gen=g) for p in pg for g in pg[p]]
 save(lines,'mit_pesos')
 rows=[];sens=[];perf=[]
 for k in ALL_H:
  d,x,cc=mtissue(k)
  d,c=aug(k,d,x,cc)
  y,cv=compare(x,ann)
  ext,ex=compare(x,annot().loc[x.columns.intersection(annot().index)])
  for a in list(ext):
   if a in ['mc_ref','mc_ox_m','CI_m','dint','tmem','mc_tm_corr','mt_mat_mt_int','mc_neutro_otra_neutro']:
    y['total_'+a]=ext[a];cv['total_'+a]=ex[a]
  # Retirar anclas de la puntuación del ajuste. Tags diferentes en cada espacio.
  assert y.columns.is_unique
  for how in MODELS:
   if how not in c:continue
   h=cleanfit(d,c[how],lot=k not in UW)
   if h is None:continue
   j,W,fr=h;Y=y.loc[j.index];l=j.libre.to_numpy(dtype=float)
   assert np.isfinite(Y.values).all()
   r=run_matrix(Y.values,l,W)
   for i,n in enumerate(y):
    f=r.iloc[i]
    rr=dict(area=k,modelo=how,senal=n,n=len(j),n1=int(l.sum()),gl=len(j)-W.shape[1]-1,frac=fr,**cv[n],**routine(f,None))
    if n=='mc_rango':
     for a0 in ['cambio','cambio_li','cambio_ls']:rr[a0]=None
    if n in MAIN and how in ['local','cel_sin','amplia_cs','externo_pre']:
     rr['r_rangos']=partial(Y[n].rank().values,l,W)
     labels=j.groupby('lote').indices if k not in UW else None
     if k in PRIM_H and how in ['local','cel_sin'] and n in ['mc_ref','tmem','CI_m']:
      rr.update(permute(Y[n],l,W,labels,41977+ALL_H.index(k),B=29999))
     if labels and n=='mc_ref':
      b=[]
      for label in labels:
       u=cleanfit(j[j.lote!=label],c[how],lot=True)
       if u:
        a,ww,_=u;b.append(run_matrix(Y.loc[a.index,[n]].values,a.libre,ww).iloc[0].b)
      rr.update(lotes=len(b),lote_min=min(b),lote_max=max(b))
    rows.append(rr)
   perf.append(dict(area=k,modelo=how,n=len(j),n1=int(l.sum()),ajuste=','.join(c[how]),gl=len(j)-W.shape[1]-1,frac=fr))
  print(k,len(x.columns),flush=True)
 t=pd.DataFrame(rows)
 for h in MODELS:
  for signal in ['mc_ref','tmem','CI_m','mc_ox_m']:
   m=t.area.isin(PRIM_H)&t.modelo.eq(h)&t.senal.eq(signal)
   n=m.sum()
   if n:t.loc[m,'holm4']=holm(list(t.loc[m,'p'])+[1.]*(4-n))[:n]
 t['q']=bh(t.p.fillna(1))
 save(t,'mit_cognicion');save(perf,'mit_ajustes')
 print(report(t[t.senal.eq('mc_ref')&t.modelo.eq('cel_sin')],'area n gl cambio r r_rangos p p_perm holm4 q mismo lote_min lote_max',5))
 print(t[t.senal.isin(['mc_ref','mc_ox_m','CI_m','tmem','dint'])&t.modelo.eq('cel_sin')].pivot(index='area',columns='senal',values='r').round(3).to_string())
 return t
if __name__=='__main__':scan()
