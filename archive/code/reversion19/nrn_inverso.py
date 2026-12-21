from nrn_externas import *
from auditar_nerve import data0 as raw14,split7,contrast,samples
from itertools import combinations
def tissue():
 for year in [2026,2025,2022]:
  d,x,y=plprep(year,'placas')
  yield str(year),x-y,x,y
 z,l=initial(R,F)
 yield 'incipiente',z.T,z.T.loc[l],z.T.loc[~l]
def weight(x,sigma):
 if sigma=='pct':return weigh(x)
 if sigma=='bruta':return norm_w(x)
 if sigma=='rango':return norm_w(x.rank(pct=True)-.5)
 if sigma=='igual':return splitmean(x)
def test35(t):
 a=t[split7(3)]
 d,se=contrast(a,3)
 stat=d/se
 k=max(se[0],1.e-12)
 return dict(b=d[0],se=se[0],t=stat[0],p_st=2*stats.t.sf(abs(stat[0]),5),p_t=(abs(stat)>=abs(stat[0])-1.e-10).mean(),
  p_d=(abs(d)>=abs(d[0])-1.e-10).mean(),mejores=int((stat>=stat[0]-1.e-10).sum()),completa=bool((t[:3].min()>t[3:].max())or(t[:3].max()<t[3:].min())),rango_min=t.min(),rango_max=t.max())
@lru_cache(None)
def r0():
 ann,x=raw14(F/'mmc11.xlsx')
 cur=source14()[0]
 assert cur.index.isin(ann.index).all()
 loc=ann.index.get_indexer(cur.index)
 z=pd.DataFrame(x[loc],index=cur.index)
 return cur,z
def decompose(a,mat):
 v=a.copy()
 b=mat.loc[a.index]
 out={}
 for name,cc in [('fondo',['promedio']),('ajuste',['promedio','peptidos','exclusivos','aa','numero_psm','tm','mit','syn_plus','neuronal','4glia'])]:
  adj=a[cc].astype(float)
  for col in ['peptidos','exclusivos','aa','numero_psm']:
   if col in adj:adj[col]=np.log1p(adj[col])
  adj['prom2']=adj.promedio**2
  adj=adj.loc[:,adj.std()>1.e-8].copy()
  Z=np.c_[np.ones(len(adj)),st(adj)]
  out[name]=pd.DataFrame(b.values-Z@(np.linalg.pinv(Z)@b.values),index=b.index)
 return {'observada':b,'cuantiles':pd.DataFrame(qnorm(b.values),index=b.index)}|out
def series():
 r,xx=r0()
 ts=list(tissue())
 common=set.intersection(*(set(t.columns) for _,t,_,_ in ts))
 rows=[];parts=[];mapgenes=[]
 for tag,t0,x,y in ts:
  h=x.mean()-y.mean()
  assert np.isfinite(h.values).all()
  if tag!='incipiente':assert np.allclose(t0.mean(),h)
  cond=r.simbolo.isin(h.index)
  labels={'todos':cond,'hcop':cond&r.coherente,'ortologo':r.humano.isin(h.index)&~r.humano.isin(removegenes()),
   'comunes':r.simbolo.isin(common),'exclusivo2':cond&r.exclusivos.ge(2),'sincel':cond&~(r.syn_plus|r.neuronal|r['4glia']),'sin216':cond&~r.grupo216,
   'sin996':cond&~r.student,'sinmit':cond&~(r.mc|r.mit),'membrana':cond&r.tm,'no_membrana':cond&~r.tm,'mit':cond&r.mc,'sinapsis':cond&r.syn_plus}
  for label,h0 in labels.items():
   a=r.loc[h0]
   if len(a)<20:continue
   sym=a.humano if label=='ortologo' else a.simbolo
   g=sym.map(h);assert g.notna().all()
   assert sym.is_unique
   for mode,mat in decompose(a,xx).items():
    for method in ['pct','bruta','rango','igual']:
     w=weight(g,method)
     if w is None:continue
     u=w@mat.loc[w.index]
     rec=dict(fuente=tag,grupo=label,modo=mode,metodo=method,genes=len(w),**test35(u.values))
     b0=mat.iloc[:,:3].mean(axis=1)-mat.iloc[:,3:].mean(axis=1)
     assert np.isclose(rec['b'],w@b0.loc[w.index])
     rec['pearson']=b0.corr(g);rec['spearman']=b0.corr(g,method='spearman')
     rows.append(rec)
     if label=='todos' and mode=='observada' and method=='pct':
      cot=w*b0.loc[w.index]
      vv=a.loc[w.index].copy()
      vv['aporte']=cot
      assert np.isclose(vv.aporte.sum(),rec['b'])
      vv['fondo']=np.where(vv.mc|vv.mit,'mito',np.where(vv.syn_plus,'sinaptica',np.where(vv['4glia'],'glia',np.where(vv.neuronal,'neurona','otras'))))
      vv['referencia']=g.loc[vv.index];vv['w']=w
      vv['fuente']=tag
      mapgenes.append(vv[['fuente','simbolo','n_hcop','coherente','fondo','tm','b','promedio','referencia','w','aporte','grupo216']])
      for cat,part in vv.groupby('fondo'):
       parts.append(dict(fuente=tag,fondo=cat,n=len(part),aporte=part.aporte.sum(),frac=part.aporte.sum()/rec['b'],negativos=(part.aporte<0).sum()))
  print(tag,len(rows),flush=True)
 a=pd.DataFrame(rows)
 m=a.grupo.eq('todos')&a.modo.eq('observada')&a.metodo.eq('pct')
 assert m.sum()==4
 a.loc[m,'holm4']=holm(a.loc[m,'p_t']);a['q']=bh(a.p_t)
 save(a,'nrn_inverso');save(parts,'nrn_aporte');save(pd.concat(mapgenes,ignore_index=True),'nrn_aporte_genes')
 print(report(a[m],'fuente genes b t p_t p_d holm4 completa pearson spearman',4))
if __name__=='__main__':series()
