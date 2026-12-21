from pv_sub_especifico import *
from hurst_local import mix,covars
from itertools import permutations
def getsource():
 q=tab('pv_sub_ficha').set_index('gen')
 p=q[[n for n in q if n.startswith('proporcion_')]].copy()
 groups={}
 for k in ['LCM','purificadas','cultivo']:
  w=p[[n for n in p if n.startswith('proporcion_'+k+'_')]].dropna()
  w.columns=[v.split('_')[-1] for v in w.columns];groups[k]=w
 return q,groups
def variants(Q,x,groups):
 j=Q.loc[Q.index.intersection(x.columns)]
 weights={};cnt=[]
 def add(k,t,tgt='b',wt=None):
  if len(t)<10:return
  a=t.elegida
  if wt is None:
   if tgt=='b':v=normalized(t.b)
   elif tgt=='elegida' and min(sum(a),sum(~a))>=2:v=(a/sum(a)-(~a)/sum(~a)).values
   else:return
  else:v=wt
  assert abs(v.sum())<1.e-7
  weights[k]=pd.Series(v,index=t.index)
  cnt.append(dict(perfil=k,n=len(t),dianas=int(a.sum()),excluidas=len(j)-len(t)))
 for lab,sel in [('completa',np.ones(len(j),bool)),('sin4',~j.index.isin(Q4)),('sin50',~j.elegida),('sin_paas',~j.paas),('sin_paas_alt',~j.paas_mas),('sin_lisosoma',~j.endo_lyso),('sin_sinapsis',~j.syn_plus),('sin_mito',~j.mit),('sin_mit_sin',~(j.mit|j.syn_plus)),('sin_tres',~(j.mit|j.syn_plus|j.endo_lyso)),('sin_APP',~j.index.isin(['APP','APOE','CLU','GFAP','MAPT','PLD3','SMOC1','C1QA','C1QB','C1QC'])),('solo_paas',j.paas),('solo_lisosoma',j.endo_lyso),('solo_nueve',j.controles),('recorte',j.b.abs().rank(pct=True)<=.99)]:
  tab0=j.loc[sel]
  add(lab,tab0)
  add('media_'+lab,tab0,'elegida')
 shared=sorted(set.intersection(*[set(df.index)for df in groups.values()]))
 agree=pd.DataFrame({k:df.loc[shared].idxmax(axis=1) for k,df in groups.items()})
 agree=agree[agree.nunique(axis=1)==1]
 for label,u in [('todas',j),('acuerdo',j.loc[j.index.intersection(agree.index)])]:
  if label=='acuerdo':
   add('acuerdo',u);add('media_acuerdo',u,'elegida')
   neuron=agree.reindex(u.index).LCM=='Neuron'
   add('acuerdo_neuronal',u[neuron]);add('acuerdo_glia',u[~neuron])
  for key,d in groups.items():
   t=u.loc[u.index.intersection(d.index)];ref=d.loc[t.index]
   if label=='todas':
    add(key,t);add('media_'+key,t,'elegida')
    add('neuro_'+key,t[ref.idxmax(axis=1)=='Neuron'])
    add('glia_'+key,t[ref.idxmax(axis=1)!='Neuron'])
   Z=np.c_[np.ones(len(ref)),ref.iloc[:,1:].to_numpy()]
   for tag,raw in [('local',t.b.to_numpy()),('media',t.elegida.to_numpy(float))]:
    if raw.std()<1.e-10:continue
    resid=raw-Z@np.linalg.lstsq(Z,raw,rcond=None)[0]
    assert np.max(abs(resid@Z))<1.e-7
    add(label+'_'+key+'_'+tag,t,wt=normalized(resid))
 W=pd.DataFrame(weights,index=j.index).fillna(0.)
 assert np.max(np.abs(W.sum().to_numpy()))<1e-8
 return x[W.index]@W,pd.DataFrame(cnt)
def unconfounded(d,x,cc):
 y=d.libre.to_numpy(dtype=float)
 Z=covars(d,['lote']+cc)
 assert np.linalg.matrix_rank(Z)==Z.shape[1]
 t=regress_many(x.loc[d.index],y,Z);assert t is not None
 return t
def partition(X):
 d,x,cc,v=gen('P2')
 common=mix(d[d.alta==1].dropna(subset=cc['lesiones']),'libre')
 Z=covars(common,['lote']+cc['lesiones'])
 M=np.c_[Z,common.libre];h=(M*np.linalg.pinv(M).T).sum(axis=1)
 assert (h>.99999).sum()==1
 c=common.iloc[np.flatnonzero(h<.99999)]
 u=d[d.alta==1];t=unconfounded(u,X,cc['basico']).assign(variante='50')
 extra=['lewy','tdp','macro','micro'];sets={}
 for mask in range(16):
  labs=[k for i,k in enumerate(extra)if (mask>>i)&1]
  result=unconfounded(c,X,cc['basico']+labs)
  sets[frozenset(labs)]=result.assign(variante='_'.join(labs)if labs else '42')
 re=pd.concat([t]+list(sets.values()),ignore_index=True)
 frames=[]
 for k in ['r','b','mejora']:
  gains=[]
  for seq in permutations(extra):
   pre=sets[frozenset()]
   for i,z in enumerate(seq):
    nxt=sets[frozenset(seq[:i+1])]
    gains.append(pd.DataFrame(dict(perfil=pre.perfil,lesion=z,dif=nxt[k]-pre[k])))
    pre=nxt
  change=pd.concat(gains,ignore_index=True).groupby(['perfil','lesion']).dif.agg(['mean','min','max','count']).reset_index()
  delta=sets[frozenset(extra)].set_index('perfil')[k]-sets[frozenset()].set_index('perfil')[k]
  assert np.allclose(change.groupby('perfil')['mean'].sum().sort_index(),delta.sort_index())
  frames.append(change.assign(medida=k))
 return re,pd.concat(frames,ignore_index=True)
def go():
 q,maps=getsource();r=[];stud=[];chg=[];deltas=[];pieces=[]
 for k in SITES:
  u,Z,x,y,H,c=grams(k)
  W,cnt=variants(q,x,maps)
  b=regress_many(W,y,Z)
  assert b is not None
  fit=b.merge(cnt.rename(columns={'n':'genes'}),on='perfil',validate='1:1')
  r.append(fit.assign(serie=k))
  if k=='P2':
   t,s=partition(W[['completa','media_completa','media_solo_nueve','sin50','sin_mit_sin','todas_purificadas_local']])
   chg.append(t);deltas.append(s)
  # Aporte aditivo a la pendiente clínica. La unidad de incertidumbre sigue siendo la persona.
  J=q.loc[q.index.intersection(x.columns)];rx=x[J.index].to_numpy()
  h=H@y;beta=rx.T@h/(h@h)
  b=pd.Series(beta-beta.mean(),index=J.index)
  v=pd.Series(normalized(J.b),index=J.index)
  prod=b*v;tot=prod.sum()
  assert np.isclose(tot,float(fit.loc[fit.perfil=='completa','b'].iloc[0]))
  for ref,dg in maps.items():
   aa=dg.idxmax(axis=1).reindex(prod.index).fillna('no_medido')
   for f,g in prod.groupby(aa):
    pieces.append(dict(serie=k,referencia=ref,clase=f,n=len(g),pendiente=tot,suma=g.sum(),fraccion=g.sum()/tot))
  print(k,len(W),flush=True)
 a=pd.concat(r,ignore_index=True);a['holm']=holm(a.p)
 up=tab('pv_sub_hum_asociacion');u=up[up.principal&up.perfil.isin(['perfil_local','media_50'])]
 d=a[a.perfil.isin(['completa','media_completa'])].copy()
 d['perfil']=d.perfil.replace({'completa':'perfil_local','media_completa':'media_50'})
 m=d.merge(u,on=['serie','perfil'],validate='1:1')
 assert len(m)==10 and np.allclose(m.b_x,m.b_y)and np.allclose(m.r_x,m.r_y)
 for label,t in dict(ajustes=a,p2=pd.concat(chg),descompone=pd.concat(deltas),aportes=pd.DataFrame(pieces)).items():save(t,'pv_sub_reparte_'+label)
 print(a[a.perfil.isin(['completa','media_completa','media_solo_nueve','sin_paas','sin_lisosoma','sin_mito','sin_mit_sin','sin_tres','acuerdo_neuronal','acuerdo_glia','todas_purificadas_local'])].pivot(index='perfil',columns='serie',values='r').round(3).to_string())
 print(chg[0].query("variante in ['50','42','lewy_tdp_macro_micro'] and perfil in ['completa','media_completa']")[['variante','perfil','n','r','p']].round(5).to_string(index=False))
if __name__=='__main__':go()
