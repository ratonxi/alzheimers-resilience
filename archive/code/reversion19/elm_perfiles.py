from elmkvist import *
from gvd_hipocampo import read_raw,ind
from gvd_lectura import calc
from gvd_cognicion import data0,genes,mapped,PRIM_H,ALL_H,run_matrix,cleanfit,routine,permute,UW
from gvb_contraste import scoped,stats_set
from razon_composicion import REFS
from dos_mapas import map_data
from map1b_espacio import exact_change
PRF=['dos','dos_centro','continua']
@lru_cache(None)
def elm():
 s=tab('elm_opuestas_ac').set_index('clave')
 robust=s[['estable_arit','estable_med','estable_omitir']].all(axis=1)
 s['dos']=s.replica.where(robust,0)
 b=st(s.delta_des)+st(s.delta_val)
 s['continua']=b/2
 g=[];res=[];adj=[]
 for k in ORD:
  v,m,gn=extract(k,'ac')
  v=v.loc[s.index];q=v-v.median(axis=0)
  t=diffmat(q.values,m,False);t.index=v.index;t=t.add_prefix('c'+str(k)+'_')
  s=s.join(t)
  r=s['S'+str(k)+'_b']
  res.append(dict(tabla=k,total=len(s),media=r.mean(),mediana=r.median(),centro=(v.median(axis=0).values[m].mean()-v.median(axis=0).values[~m].mean())))
 signs=np.array([-1,1,-1,1])[:,None]
 g=np.array([s['c'+str(k)+'_b'] for k in ORD])
 u=np.where((g*signs>0).all(0),1,np.where((g*signs<0).all(0),-1,0))
 s['centro_simple']=u
 for key in ['arit','med','omitir']:
  z=np.array([s['c'+str(k)+'_'+(key if key!='omitir' else 'li_omitir')] for k in ORD])
  if key=='omitir':
   high=np.array([s['c'+str(k)+'_ls_omitir'] for k in ORD])
   z=np.where((signs*u)>0,z,high)
  u=np.where((z*signs*u>0).all(0),u,0)
 s['dos_centro']=u
 s['ambos']=np.where(s.dos.eq(u),u,0)
 p=s[['gen','dos','centro_simple','dos_centro','ambos','continua']].copy()
 save(p.reset_index(),'elm_pesos')
 save(res,'elm_centro')
 assert not s.gen.duplicated().any()
 return p[p.gen.notna()].reset_index().set_index('gen')
def odds():
 e=elm()
 cats=panels();gn=e.index.intersection(cats.index);q=cats.loc[gn]
 rows=[]
 for t in ['dos','dos_centro','ambos']:
  for orientation in [1,-1]:
   z=e.loc[gn,t]==orientation
   for k in q:
    w=q[k].astype(bool)
    if w.sum()<10 or (~w).sum()<10:continue
    a=int((z&w).sum());b=int((z&~w).sum());c=int((~z&w).sum());d=int((~z&~w).sum())
    r=stats.fisher_exact([[a,b],[c,d]])
    rows.append(dict(nombre=t,dir=orientation,panel=k,n=a+b,disponibles=len(q),en_lista=a,en_todos=a+c,or_val=r.statistic,p=r.pvalue))
 v=pd.DataFrame(rows);v['q']=bh(v.p);save(v,'elm_categoria')
 return v
def score(x,weights,how='continua',min_n=3):
 g=weights.dropna().index.intersection(x.columns);w=weights[g]
 if how=='continua':
  if len(g)<20:return None,{}
  xw=st(w)/(len(w)-1)
  return pd.Series(x[g].values@xw,index=x.index),dict(genes=len(w))
 a=w[w==1].index;b=w[w==-1].index;rest=w[w==0].index
 if how=='arriba':b=rest
 if how=='abajo':a=rest
 if min(len(a),len(b))<min_n:return None,{}
 return x[a].mean(axis=1)-x[b].mean(axis=1),dict(genes=len(a)+len(b),arriba=len(a),abajo=len(b))
def gvd_refs(keep):
 d=external().reindex(keep);s=d.dropna(subset=['SP','ovillo'])
 # Sólo puede descontarse el componente lineal SP en la intersección.
 x=np.c_[np.ones(len(s)),st(s.SP)]
 z=s.ovillo-x@np.linalg.lstsq(x,s.ovillo,rcond=None)[0]
 y=tab('gvb_proteoma')
 u=y[y.grupo.eq('t')].set_index('gen').b
 return {'SP':d.SP.dropna(),'AT8_GVD':d.ovillo.dropna(),'AT8_GVD_aj':z,'tau_raton':u}
def external_projections():
 rows=[];sens=[];pairs={}
 cats=panels()
 for k in ORD:
  z,m,gn=extract(k,'gen');x=z.T
  g=z.index
  refs=gvd_refs(g)
  c=cats.reindex(g).eq(True)
  tmp=pd.DataFrame(index=x.index)
  for tag,nm in [('todo',g),('sin_mit',g[~c.mit]),('sin_syn',g[~c.syn_plus]),('sin_glia',g[~c['4glia']]),('sin_mem',g[~c.mem]),('sin_tau',g.drop('MAPT',errors='ignore'))]:
   for key,w in refs.items():
    u=w.reindex(nm).dropna()
    y,meta=score(x,u)
    ef=y.values[m].mean()-y.values[~m].mean()
    z0=nulo(len(m),sum(m))@y.values
    p=float((abs(z0)>=abs(ef)-1.e-10).mean())
    r=diffmat(y.values[None,:],m,False).iloc[0].to_dict()
    assert abs(r['b']-ef)<1.e-10
    assert np.isclose(y.mean(),x[u.index].mean().corr(u)*x[u.index].mean().std(),atol=1.e-10)
    r['pt']=r.pop('p')
    obs=x.iloc[m].mean()-x.iloc[~m].mean()
    rho=obs[u.index].corr(u,method='spearman')
    d=dict(tabla=k,firma=key,ajuste=tag,n=len(m),ad=sum(m),p=p,**r,**meta,rho=rho)
    if tag=='todo':rows.append(d);tmp[key]=y
    else:sens.append(d)
  if k in [3,6]:pairs[k]=tmp,m
 a=pd.DataFrame(rows);a['holm']=holm(a.p);save(a,'elm_proyectar')
 t=pd.DataFrame(sens);t['q']=bh(t.p);save(t,'elm_proyectar_sens')
 # Recalcular la versión condicional de la interacción únicamente con genes idénticos.
 common=extract(3,'gen')[0].index.intersection(extract(6,'gen')[0].index)
 x=extract(3,'gen')[0].T;y,m,_=extract(6,'gen');y=y.T
 idx=y.index.intersection(x.index)
 d=(y.loc[idx,common]-x.loc[idx,common])
 assert len(idx)==len(m)
 vals=[]
 for key,w in gvd_refs(common).items():
  z,meta=score(d,w)
  r=diffmat(z.to_numpy()[None,:],m,False).iloc[0].to_dict()
  a0=nulo(len(m),m.sum())@z.values;pv=(abs(a0)>=abs(r['b'])-1.e-10).mean()
  vals.append(dict(firma=key,n=len(m),p_perm=pv,**r,**meta))
 tmp=pd.DataFrame(vals);tmp['holm']=holm(tmp.p_perm);save(tmp,'elm_proyectar_diferencia')
 return a
def allscores(x,sens=False):
 e=elm()
 g=e.index.intersection(x.columns);w=e.loc[g]
 out={};cv={}
 def add(tag,mx,how):
  y,info=score(x,mx,how)
  if y is not None:out[tag]=y;cv[tag]=info
 for key in ['dos','dos_centro','ambos','continua']:
  add(key,w[key],'continua' if key=='continua' else 'diferencia')
  if key!='continua':
   for j in ['arriba','abajo']:add(key+'_'+j,w[key],j)
 if sens:
  p=panels().reindex(g).eq(True)
  for tag,idx in [('mit',p.mit),('syn',p.syn_plus),('neurona',p.neuronal),('mem',p.mem),('extremos',w.continua.abs().rank(ascending=False)<=10),('A2',w.index=='EEF1A2'),('sinaptica',p.syn_plus|p.mem|p.mit)]:
   for key in PRF:
    add(key+'_sin_'+tag,w.loc[~idx,key],'continua' if key=='continua' else 'diferencia')
 return pd.DataFrame(out),cv
if __name__=='__main__':
 t=elm()
 print(t[['dos','dos_centro','ambos','centro_simple']].apply(lambda s:s.value_counts()).to_string())
 print(t.loc['EEF1A2'].to_dict())
 h=odds()
 print(h[(h.q<.05)&(h.nombre=='dos')][['dir','panel','n','en_lista','en_todos','or_val','q']].sort_values('q').head(9).round(5).to_string(index=False))
 v=external_projections()
 print(v[['tabla','firma','genes','b','rho','p','holm']].round(5).to_string(index=False))
