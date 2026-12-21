from gvd_paneles import *
from razon_composicion import raw,signals,covariates,FR,CHI,UW,cleanfit,select,source
from xenium_perfiles import gene_prot
from uw_proteoma import run_matrix
from hurst_prueba import routine
PRIM_H=['BA37','SMTG','banner','rosmap']
ALL_H=FR+CHI+UW+['BA37-BA6']
@lru_cache(None)
def accessions():
 d=pd.read_csv(F/'uniprot_human_20261220.tsv.gz',sep='\t',low_memory=False)
 t=d.set_index('Entry')['Gene Names (primary)'].dropna()
 assert t.index.is_unique
 return t
def mapped(k,x):
 a=pd.Series(x.columns,index=x.columns,dtype='str')
 new0=a.str.replace(r'-\d+$','',regex=True).map(accessions())
 f0=gene_prot(x.columns,k if k!='BA37-BA6' else 'BA37')
 # No uso del mnemónico de SwissProt como si fuera el símbolo humano de un gen.
 f0=f0.where(f0.str.fullmatch('[a-zA-Z0-9._-]+').fillna(False))
 fb=f0.where(f0.isin(upan().index)) if k in UW else f0
 new1=new0.fillna(fb)
 return {'completa':new1,'actual':new0,'previa':f0,'unica':new1.where(~new1.duplicated(keep=False)),'acuerdo':new0.where(new0==f0)}
def genes(t,g):return t.T.groupby(g).mean().T
@lru_cache(None)
def references0():
 w=gr()
 m,e=read_raw()
 z=e.dropna(axis=1)
 central=w.SP.reindex(z.columns).dropna()
 assert len(central)==797
 a,b,c,d=ind(m)
 u=e.loc[np.r_[a,b,c,d]].dropna(axis=1)
 tog=((u.loc[b].mean()-u.loc[a].mean())+(u.loc[d].mean()-u.loc[c].mean()))/2
 out={k:w[k].dropna() for k in STRUCT+['SO','SR','SLM','Humano_raw']}
 out.update({'SP797':central,'GVD_AT8':tog,'GVD_AT8_797':tog.reindex(central.index)})
 for name in ['rib','rbp_plus','mem','nuc','rbp_mem','syn_plus','rbp_mem_nuc','traduccion']:
  gg=omit_profiles(w.SP.dropna().index)[name]
  out['sin_'+name]=w.SP[gg]
 return out
def axis0(q,w):
 g=q.columns.intersection(w.index)
 assert len(g)>=25
 x=q[g].to_numpy(dtype=float)
 v=w.loc[g].to_numpy(dtype=float)
 b=st(v)/(len(v)-1)
 return pd.Series(x@b,index=q.index),len(g)
def indicators(k,t,compare=True):
 maps=mapped(k,t);q=genes(t,maps['completa'])
 weights0=references0()
 out={};cv={}
 for tag,w in weights0.items():
  out[tag],cv[tag]=axis0(q,w)
 if compare:
  for variant,gn in maps.items():
   if variant=='completa':continue
   out['SP_'+variant],cv['SP_'+variant]=axis0(genes(t,gn),weights0['SP'])
  h=q.columns.intersection(weights0['SP'].index)
  v=weights0['SP'][h];u=q[h]
  out['SP_cuartil']=u.loc[:,v>=v.quantile(.75)].mean(axis=1)-u.loc[:,v<=v.quantile(.25)].mean(axis=1)
  cv['SP_cuartil']=int(((v>=v.quantile(.75))|(v<=v.quantile(.25))).sum())
  out['SP_rangos'],cv['SP_rangos']=axis0(u.rank(axis=1),v.rank())
  out['SP_top5'],cv['SP_top5']=axis0(u,v.clip(*v.quantile([.05,.95]).tolist()))
 return pd.DataFrame(out),cv
def partial(y,x,Z):
 H=np.eye(len(x))-Z@np.linalg.pinv(Z)
 a=H@x;b=H@y
 return a@b/np.linalg.norm(a)/np.linalg.norm(b)
def permute(y,x,Z,g,seed,B=99999):
 y,x=np.asarray(y,float),np.asarray(x,float)
 n=len(y);H=np.eye(n)-Z@np.linalg.pinv(Z);a=H@x;b=H@y
 obs=a@b/np.linalg.norm(a)/np.linalg.norm(b)
 rng=np.random.default_rng(seed)
 units=[np.arange(n)] if g is None else list(g.values())
 ids=np.concatenate(units);assert np.array_equal(np.sort(ids),np.arange(n))
 ge=0;ok=0;bt=1500
 for i in range(0,B,bt):
  n0=min(B-i,bt)
  u=np.tile(a,(n0,1))
  for block in units:u[:,block]=rng.permuted(u[:,block],axis=1)
  v=u@H
  est=v@b/np.linalg.norm(v,axis=1)/np.linalg.norm(b)
  ge+=int((abs(est)>=abs(obs)-1.e-10).sum());ok+=len(est)
 assert B==ok
 return dict(p_perm=(ge+1)/(B+1),B=B,seed=seed)
def data0(k):
 d,t,src=raw(k);z,tab0=signals(t)
 cc=covariates(k,src,z)
 a=d.join(z)
 q=cleanfit(a,cc['local'],lot=k not in UW)
 assert q is not None
 j,Z,fr=q
 if k!='BA37-BA6':
  f,x,S,adj=select(k,'local')
  assert f.index.equals(j.index) and np.allclose(Z,S)
 else:
  x=t.loc[j.index].drop(columns=['P05067','P10636'],errors='ignore').dropna(axis=1)
  x=x.loc[:,x.std()>1.e-9]
 return j,x,cc
def go():
 rows=[];sens=[];corr=[]
 for k in ALL_H:
  d,x,cc=data0(k)
  scores,cv=indicators(k,x)
  ss=d.join(scores)
  for comp,adj in cc.items():
   if comp not in ['local','previo','balance','celula','sinapsis','cel_sin','todo','amplio']:continue
   h=cleanfit(ss,adj,lot=k not in UW)
   if h is None:continue
   u,Z,fr=h
   keys=list(scores.columns) if comp=='local' else ['SP','SP797','GVD_AT8','GVD_AT8_797','Rata','Humano']
   y=u[keys].to_numpy(dtype=float);l=u.libre.to_numpy(dtype=float)
   R0=run_matrix(y,l,Z)
   H=np.eye(len(l))-Z@np.linalg.pinv(Z)
   if comp=='local':
    for v in ['c_Neuro','c_Astro','c_Pre','c_Post','PRE','NRN1','VGF','SCG2','c_Mito','c_Oligo','c_Vaso','c_Micro','GVD_AT8']:
     if v in u and not u[v].isna().any():corr.append(dict(area=k,gen=v,r=partial(u.SP,u[v],Z),bruta=u.SP.corr(u[v])))
   for i,name in enumerate(keys):
    r=R0.iloc[i];assert np.isclose(partial(y[:,i],l,Z),r.r)
    out=dict(area=k,senal=name,modelo=comp,n=len(l),n1=int(l.sum()),gl=len(l)-Z.shape[1]-1,genes=cv[name],ajuste=','.join(adj),**routine(r,None))
    if name=='SP' and comp=='local':
     g=u.groupby('lote').indices if k not in UW else None
     out.update(permute(y[:,i],l,Z,g,43812+ALL_H.index(k)))
     out['r_rangos']=partial(rankdata(y[:,i]),l,Z)
     out['etiquetas']=len(g) if g is not None else 1
     if g is not None:
      val=[]
      for key in g:
       k0=u[u.lote.ne(key)]
       h0=cleanfit(k0,adj,lot=True)
       if h0:
        k1,X,q=h0;val.append(run_matrix(k1[['SP']].values,k1.libre.values,X).iloc[0].b)
      out['lote_min']=min(val);out['lote_max']=max(val)
     print(k,len(l),cv[name],round(r.r,3),round(r.p,6),out['p_perm'],flush=True)
    rows.append(out)
  # Recompute after excluding all cell and synapse panel members from the projected profile as a sensitivity check.
  from razon_composicion import allref,VG,SC,tag_col
  drop0=set(v for a in allref().values() for v in a)|{VG,SC,tag_col(k)}
  z=x.drop(columns=list(drop0),errors='ignore')
  g=genes(z,mapped(k,z)['completa'])
  sp,nsp=axis0(g,references0()['SP'])
  for ca in ['local','previo','celula','sinapsis','todo']:
   h=cleanfit(d.assign(spx=sp),cc[ca],lot=k not in UW)
   if not h:continue
   s0,t0,_=h;r=run_matrix(s0[['spx']].values,s0.libre.values,t0).iloc[0]
   sens.append(dict(area=k,modelo=ca,n=len(s0),genes=nsp,**routine(r,None)))
 a=pd.DataFrame(rows);a['q_expl']=bh(a.p)
 first=a[a.area.isin(PRIM_H)&a.modelo.eq('local')&a.senal.eq('SP')].copy()
 assert len(first)==4;first['holm4']=holm(first.p);first['holm4_perm']=holm(first.p_perm)
 save(first,'sp_cognicion');save(a,'sp_modelos');save(sens,'sp_sin_panel');save(corr,'sp_componentes')
 print(report(first,'area n n1 genes r r_rangos cambio cambio_li cambio_ls p p_perm holm4 holm4_perm'))
if __name__=='__main__':go()
