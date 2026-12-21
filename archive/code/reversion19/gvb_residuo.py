from gvb_contraste import *
from gvd_hipocampo import read_raw
def methods():
 a=tab('gvb_proteoma')
 u=external();cat=panels();p=upan()
 rows=[];sens=[];indiv=[];aa=[]
 m,e=read_raw()
 for cond in ['t','g']:
  s=scoped();s=s[s.index.get_level_values('group').isin(['c',cond])].dropna(axis=1)
  diff=s.xs(cond,level='group')-s.xs('c',level='group')
  w=human(None,s.columns,['SP'])
  r=diff.mean()[w.index]
  v=pd.DataFrame({'b':r,'residuo':w,'aporte':st(w)*r/(len(w)-1),'n':len(w)},index=w.index)
  v=v.join(u[['SP','ovillo']]).assign(grupo=cond)
  assert np.isclose(v.aporte.sum(),tab('gvb_firmas').query("metodo=='PG.MaxLFQ' and not estricto and grupo==@cond and firma=='ovillo_SP'").b.iloc[0])
  order=v.aporte.abs().sort_values(ascending=False).index
  h=s.columns.intersection(cat.index)
  ref=cat.reindex(w.index)
  c=ref.eq(True);use=w.index
  human_means=e.loc[m.type.eq('control')].mean()
  jj=u.loc[w.index,['SP','ovillo']].join(p[['ln_aa','tm']]);jj['hum']=human_means
  jj['ab']=s.xs('c',level='group').mean(axis=0).reindex(jj.index)
  def score0(nm,subset,features=['SP']):
   j=jj.loc[subset,['ovillo']+features].dropna().astype(float)
   x=np.c_[np.ones(len(j)),st(j[features])]
   t=j.ovillo.to_numpy();wei=st(t-x@np.linalg.lstsq(x,t,rcond=None)[0])
   y=diff[j.index]@wei/(len(j)-1)
   g=y.groupby(level='rep').mean();q0=scalar(g)
   return dict(grupo=cond,modelo=nm,genes=len(j),**q0,sem1=y.xs(1,level='batch').mean(),sem2=y.xs(2,level='batch').mean())
  # Momento exacto al omitir un gen para cada respuesta. La normalización de la X se recalcula.
  H=jj[['SP','ovillo']].values;Y=diff[w.index].to_numpy().T;n=len(w)
  def cov0(A,B):
   a=np.array(A);b=np.array(B)
   return (a*b).sum(0)-a*b-((a.sum(0)-a)*(b.sum(0)-b))/(n-1)
  x=H[:,0,None];z=H[:,1,None]
  partials=cov0(z,Y)-cov0(z,x)/cov0(x,x)*cov0(x,Y)
  sd=np.sqrt((cov0(z,z)-cov0(z,x)**2/cov0(x,x))/(n-2))
  deltas=partials/sd/(n-2)
  avg=deltas.reshape(n,7,2).mean(axis=-1)
  for ix in [0,1,7,67,211,n-1]:
   out=score0('comprobar',use.delete(ix))
   assert np.isclose(avg[ix].mean(),out['b'],atol=1.e-10)
  v['sin_gen']=avg.mean(axis=1)
  v['sin_gen_positivos']=(avg>0).sum(axis=1)
  v['p_sin_gen']=(abs(avg@signs(7).T)>=abs(avg.sum(axis=1,keepdims=True))-1.e-10).mean(axis=1)
  rows.append(v.reset_index().rename(columns={'index':'gen'}))
  for k,sub in [('todos',use),('sin_MAPT',use.drop('MAPT',errors='ignore')),('sin_A2',use.drop('EEF1A2',errors='ignore')),('sin_glia',use[~c['4glia']]),('sin_rib',use[~c.rib]),('sin_aa',use[~c.aa_transport]),('sin_syn',use[~c.syn_plus]),('sin_4',use[~c[['rib','4glia','aa_transport','syn_plus']].any(axis=1)].drop('MAPT',errors='ignore'))]+[('sin_'+str(n),use.difference(order[:n])) for n in [1,3,5,10,20,50]]:
   sens.append(score0(k,sub))
  for nm0,keys in [('abundancia',['SP','hum','ab']),('masa_membrana',['SP','hum','ab','ln_aa','tm'])]:
   sens.append(score0(nm0,use,keys));sens.append(score0('mismo_fondo_'+nm0,jj[keys].dropna().index))
  # Transportadores, comparación con el resto del proteoma medido
  g=cat.reindex(h);bg=h[~g.aa_transport];gn=h[g.aa_transport]
  for i in [None]+list(gn):
   genes=gn if i is None else gn.drop(i)
   t0=diff[genes].mean(axis=1)-diff[bg].mean(axis=1)
   rr=scalar(t0.groupby(level='rep').mean())
   aa.append(dict(grupo=cond,omite=i if i is not None else 'ninguno',genes=len(genes),**rr,sem1=t0.xs(1,level='batch').mean(),sem2=t0.xs(2,level='batch').mean()))
  for j in h:
   if not (g.at[j,'aa_transport'] or j in ['SUGP2','SQSTM1','NOP56','NRCAM','ICAM5','NFASC','MAPT','EEF1A2','EMC1','TUBAL3']):continue
   z=diff[j];t0=z-diff[bg].mean(axis=1)
   indiv.append(dict(grupo=cond,gen=j,aa=g.at[j,'aa_transport'],bruto=z.mean(),**scalar(t0.groupby(level='rep').mean()),sem1=t0.xs(1,level='batch').mean(),sem2=t0.xs(2,level='batch').mean()))
 save(pd.concat(rows),'gvb_aportes');save(sens,'gvb_ajustes');save(aa,'gvb_aa')
 h=pd.DataFrame(indiv);h['q']=bh(h.p);save(h,'gvb_individual')
 return pd.DataFrame(sens)
if __name__=='__main__':
 t=methods();print(t[t.grupo.eq('t')][['modelo','genes','b','sem1','sem2','positivos','p']].round(5).to_string(index=False))
