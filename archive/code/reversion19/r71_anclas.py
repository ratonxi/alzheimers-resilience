"""Descomponer el cambio de la estimación en las mismas personas y con los mismos anclajes."""
from r71_parear_mezcla import *
def anchors(t,v,c,s):
 key=['region','tipo','grupo','sub']
 sub=v&t.estado.eq(0)
 ni=np.flatnonzero(sub)
 blocks=t.loc[sub].groupby(key,observed=True).indices
 out=[]
 for k,h in s.groupby(key,observed=True):
  a=h.pos.to_numpy()
  b=ni[blocks[k]]
  q=abs(c[a,:2][:,None,:]-c[b,:2][None,:,:])
  adm=(q<=1).all(2)
  i,j=linear_sum_assignment(np.where(adm,np.linalg.norm(q,axis=2),10*(len(a)+1)))
  assert len(i)==len(a)and adm[i,j].all()
  tmp=h.iloc[i].copy();tmp['neg']=b[j];tmp['dist']=np.linalg.norm(q[i,j],axis=1)
  out.append(tmp)
 base=pd.concat(out).sort_index()
 assert base.pos.equals(s.pos)and base.neg.is_unique
 return base
def per(label,s,y):
 w=person(s)
 a=pavg(s,y,s.pos.values,w)
 b=pavg(s,y,s.neg.values,w)
 return dict(parejas=len(s),personas=len(a),a=a,b=b,label=label)
def arm(s,fixed,matched,y):
 ids=matched.grupo.unique()
 old=s[s.grupo.isin(ids)].copy().reset_index(drop=True)
 k=['region','tipo','grupo']
 new=matched[k].drop_duplicates()
 inter=old.merge(new,on=k,how='inner',validate='m:1')
 # At least two matches on a restricted set implies at least as many in the unrestricted set.
 assert len(inter[k].drop_duplicates())==len(new)and len(ids)==old.grupo.nunique()
 out=[per(lab,w,y)for lab,w in [('inicio',s),('personas',old),('bloques',inter),('anclas',fixed),('composicion',matched)]]
 assert out[-1]['a'].equals(out[-2]['a'])
 return out
def calc(y,t,pairs,fixed):
 rows=[];effects=[]
 rng=np.random.default_rng(11660)
 for level,new in fixed.items():
  for nm in ['ITG','MTG_ajeno','todo']:
   for h in [True,False]:
    excluded=set(t.loc[t.region.eq('ITG'),'grupo'])
    def subset(q):
     return q.loc[context(q,excluded,nm)&q.alta.eq(h)].reset_index(drop=True)
    s,ab,ex=map(subset,[pairs['base'],new,pairs[level]])
    if ex.grupo.nunique()<4:continue
    tag=dict(nivel=level,region=nm,alta=h)
    series=arm(s,ab,ex,y)
    pop=series[0]['a'].index
    n=len(pop)
    boot=rng.multinomial(n,[1/n]*n,4999)
    last=None
    for a in series:
     label=a['label'];ma=a['a'];mb=a['b']
     delta=(mb-ma).reindex(pop)
     skip=delta.isna().all(axis=1)
     assert not delta.isna().any(axis=1).ne(skip).any()
     z=boot@delta.fillna(0.).to_numpy();divisor=(boot@(~skip).to_numpy(float))[:,None]
     valid=divisor[:,0]>0
     sample=np.divide(z,divisor,out=np.full_like(z,np.nan),where=divisor>0)
     low,high=np.nanquantile(sample,[.025,.975],axis=0)
     dv=delta.mean().to_numpy();a0,b0=ma.mean().values,mb.mean().values
     for i,g in enumerate(MARKER):
      rows.append(dict(**tag,paso=label,gen=g,n=len(ma),pares=a['parejas'],enganche=a0[i],comparacion=b0[i],delta=dv[i],li=low[i],ls=high[i],razon=b0[i]/a0[i]if a0[i]>0 else np.nan))
     if last is not None:
      diff=dv-last[0];draw=sample-last[1];lo,hi=np.nanquantile(draw,[.025,.975],axis=0)
      for i,g in enumerate(MARKER):
       effects.append(dict(**tag,cambio=label,gen=g,n=len(ma),desde=last[2],efecto=diff[i],li=lo[i],ls=hi[i],validos=valid.sum()))
     last=(dv,sample,label)
 return pd.DataFrame(rows),pd.DataFrame(effects)
def main(cache,out):
 t,p=ingredients(cache)
 valid,B,c=design(t,p)
 pairs,eligible=pair(t,valid,c)
 fixed={k:anchors(t,valid,c,pairs[k])for k in ['principal','estrecho','amplio']}
 y=np.log1p(t[MARKER].to_numpy(dtype=float)*10000./t.u.to_numpy()[:,None])
 f,x=calc(y,t,pairs,fixed)
 for k,d in [('medias',f),('cambios',x)]:d.to_csv(out/('r71_anclas_'+k+'.tsv'),sep='\t',index=False)
 print(x.query("nivel=='principal' and region=='todo' and gen=='RAB3B'").round(4).to_string(index=False))
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
