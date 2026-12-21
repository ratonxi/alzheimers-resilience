from otra_placa import *
def both_space(d,a,b,ann):
 # Each protein uses a fixed complete-case set for its four tests.
 q=d.alta
 x=a[q].to_numpy(dtype=float);y=b[q].to_numpy(dtype=float)
 w=np.isfinite(x)&np.isfinite(y)
 x=np.where(w,x,np.nan);y=np.where(w,y,np.nan)
 u=d.loc[q,'dem'].eq(1).to_numpy()
 t=pd.DataFrame({'gen':ann.gen,'uniprot':ann.uniprot,'nm':w[~u].sum(axis=0),'na':w[u].sum(axis=0)})
 t['exacta']=t.nm.eq((~u).sum())&t.na.eq(u.sum())
 return t,x,y,u
def take(m0,m1=None):
 # Unpaired mean difference uses HC3. For one group report ordinary paired t and direction.
 n=np.sum(np.isfinite(m0),axis=0)
 base=np.nanmean(m0,axis=0);v=np.nanvar(m0,axis=0,ddof=1)
 if m1 is None:
  b=base;se=np.sqrt(v/n);df=n-1
 else:
  n1=np.sum(np.isfinite(m1),axis=0)
  b=base-np.nanmean(m1,axis=0)
  se=np.sqrt(v/(n-1)+np.nanvar(m1,axis=0,ddof=1)/(n1-1))
  df=n+n1-2
 assert (se>0).all() and (df>0).all()
 p=2*stdtr(df,-abs(b/se))
 return b,se,p
def link(t,origin,x,y):
 for k,sign in origin.items():
  b,se,p=take(x[k],y.get(k))
  t['b_'+k]=b;t['se_'+k]=se;t['p_'+k]=p
  t['cola_'+k]=np.where(sign*b>0,p/2,1-p/2)
  t['rango_'+k]=stats.rankdata(-sign*b,method='min')
 return t
def conjunction(t,cols):
 t=t.copy()
 assert t.uniprot.is_unique
 w=t[['cola_'+k for k in cols]].to_numpy(dtype=float)
 prob=w.max(axis=1)
 good=(w<.5).all(axis=1)
 u=np.minimum(1,2*prob)
 t['p_union']=prob;t['p_dos']=u;t['q']=bh(prob);t['q_dos']=bh(u)
 t['bonf']=np.minimum(1,len(t)*prob);t['bonf_dos']=np.minimum(1,len(t)*u)
 t['orden']=stats.rankdata(prob,method='min')
 t['m']=len(t);t['direccion']=good
 t['positivo']=good&(t.q_dos<.05)
 return t
FAMILY=['en_MCI','en_AD','placa','vecina']
CONFIRM=['mas_local','menos_vecina']
def screen0(d,a,b,ann,limit=.80):
 df,x,y,u=both_space(d,a,b,ann)
 z=(df.nm.ge(limit*(~u).sum())&df.na.ge(limit*u.sum())).to_numpy()
 x=x[:,z];y=y[:,z];t=df[z].copy()
 f=link(t,dict(zip(FAMILY,[1,1,-1,-1])),
     {'en_MCI':(x-y)[~u],'en_AD':(x-y)[u],'placa':x[u],'vecina':y[u]},
     {'placa':x[~u],'vecina':y[~u]})
 out=conjunction(f,FAMILY)
 nr=out[out.gen.eq('VGF')].iloc[0]
 key=out.index[out.gen.eq('VGF')][0]
 q=d.loc[d.alta].assign(v=a.loc[d.alta,key],w=b.loc[d.alta,key])
 for name,signal in [('placa','v'),('vecina','w')]:
  r=regress(q,'dem',signal)
  assert np.allclose([nr[i+'_'+name] for i in ['b','se','p']],[r['b'],r['se'],r['p']])
 for name,g in [('en_MCI',0),('en_AD',1)]:
  v=stats.ttest_rel(q.loc[q.dem.eq(g),'v'],q.loc[q.dem.eq(g),'w'])
  assert np.isclose(v.pvalue,nr['p_'+name])
 return out
def screen1(d,a,b,ann,limit=.80):
 paired=a-b
 mask=np.logical_and.reduce([paired[d==name].count()>=limit*(d==name).sum() for name in ['DS','EOAD','LOAD']])
 mask&=b[d=='Control'].count()>=limit*(d=='Control').sum()
 t=ann[mask].copy()
 p=paired.loc[:,mask].to_numpy()
 bg=b.loc[:,mask].to_numpy()
 f=link(t,dict(mas_local=1,menos_vecina=-1,eo=1,load=1,ds=1),
   {'mas_local':p[d!='Control'],'menos_vecina':bg[d=='LOAD'],'eo':p[d=='EOAD'],'load':p[d=='LOAD'],'ds':p[d=='DS']},
   {'menos_vecina':bg[d=='Control']})
 f['n_pares']=np.isfinite(p).sum(0)
 f['n_load']=np.isfinite(bg[d=='LOAD']).sum(0)
 f['n_control']=np.isfinite(bg[d=='Control']).sum(0)
 return conjunction(f,CONFIRM)
def summary(t,key,limit):
 return dict(prueba=key,cobertura=limit,m=len(t),pasan_signo=t.direccion.sum(),p05=t.p_dos.lt(.05).sum(),q05=t.positivo.sum(),bonf=t.bonf_dos.lt(.05).sum(),
   min_p=t.p_dos.min(),min_q=t.q_dos.min(),lider=t.loc[t.p_dos.idxmin(),'gen'])
def main():
 raw=inputs()[:4];second=eo25()[:4]
 tables=[];record=[]
 for limit in [.8,1.]:
  a=screen0(*raw,limit);b=screen1(*second,limit)
  def add(u,q):
   t=u.copy();t['modelo']=q;t['cobertura']=limit
   record.append(summary(u,q,limit))
   tables.append(t)
  add(a,'inicial');add(b,'externa')
  ckeys=[k for k in b if k.startswith(('b_','p_','se_','cola_','n_')) and k not in ['p_union','p_dos']]
  matched=a.merge(b[['uniprot','gen']+ckeys].rename(columns={'gen':'gen_b'}),on='uniprot',how='inner',validate='one_to_one')
  add(conjunction(matched,FAMILY+CONFIRM),'seis')
  add(conjunction(matched,FAMILY+CONFIRM[:1]),'cinco')
  aa=a[~a.gen.duplicated(keep=False)&a.gen.str.fullmatch('[A-Z0-9._-]+')]
  bb=b[~b.gen.duplicated(keep=False)&b.gen.str.fullmatch('[A-Z0-9._-]+')]
  unique=aa.merge(bb[['uniprot','gen']+ckeys].rename(columns={'uniprot':'uniprot_b'}),on='gen',how='inner',validate='one_to_one')
  add(conjunction(unique,FAMILY+CONFIRM),'genes')
 g=pd.concat(tables,ignore_index=True);s=pd.DataFrame(record)
 g.to_parquet(C/'vgf_total.parquet',index=False)
 save(s,'vgf_censo');save(g[g.gen.eq('VGF')],'vgf_interseccion')
 save(g[g.orden.le(20)|g.gen.isin(['TMEM30A','ATP8A1','PLD3','NRN1','VGF','RPH3A','CPE','SYN1','SCG5','CHGA','CHGB','PDYN','PCSK1N','NPTX2','SH3GL1','SCG2','SCG3','PCSK2'])],'vgf_puestos')
 print(report(s,'prueba cobertura m pasan_signo p05 q05 bonf lider',5))
 print(report(g[g.gen.eq('VGF')],'modelo cobertura m orden b_en_MCI b_en_AD b_placa b_vecina b_mas_local b_menos_vecina p_dos q_dos bonf_dos',5))
 print(report(g.query("modelo=='inicial' and cobertura==.8 and orden<=10"),'gen orden b_en_MCI b_en_AD b_placa b_vecina p_dos q_dos bonf_dos',5))
if __name__=='__main__':main()
