from uw_directo import *
from scipy.special import stdtr
def run_matrix(y,x,w=None):
 n=y.shape[0]
 if w is None:w=np.ones((n,1))
 x=np.asarray(x,float);y=np.asarray(y,float)
 W=np.c_[w,x-x.mean()]
 U=np.linalg.pinv(W)
 k=W.shape[1];lev=(U.T*W).sum(1)
 assert np.linalg.matrix_rank(W)==k and np.max(lev)<.995
 H=np.eye(n)-w@np.linalg.pinv(w)
 WY=U@y;b=WY[-1]
 u=y-W@WY;e=u/(1-lev[:,None])
 se=np.linalg.norm(e*U[-1,:,None],axis=0)
 t=b/se;p=2*stdtr(n-k,-abs(t))
 ci=se*stats.t.ppf(.975,n-k)
 v=H@y;h=H@x
 r=(h@v)/(np.linalg.norm(h)*np.linalg.norm(v,axis=0))
 lo=v/H.diagonal()[:,None]
 coef=b[None,:]-U[-1,:,None]*e
 return pd.DataFrame(dict(n=n,b=b,se=se,p=p,r=r,li=b-ci,ls=b+ci,mejora=100*(1.-np.linalg.norm(e,axis=0)/np.linalg.norm(lo,axis=0)),mismos=(np.sign(coef)==np.sign(b)).sum(axis=0)))
def standard_scan():
 results=[];summ=[]
 for reg in REGIONS:
  d,x,w=single(reg)
  y=x.loc[:,x.loc[d.alta].notna().all(axis=0)]
  u=w.set_index('nombre').loc[y.columns].uniprot
  assert u.is_unique and np.isfinite(y[d.alta].to_numpy()).all()
  d['REFER']=y[USYN].mean(axis=1)
  for tag,f,adj in grid(d):
   if tag not in ['crudo','base','patologia','b3','origen_ACT']:continue
   for mode in ['absoluta','relativa','ajustada']:
    v=f.copy()
    feats=adj+(['REFER'] if mode=='ajustada' else [])
    xx=y.loc[v.index].drop(columns=USYN if mode!='absoluta' else [])
    if mode=='relativa':xx=xx.sub(v.REFER,axis=0)
    r=run_matrix(xx.values,v.rad,matrix(v,feats))
    assert np.isfinite(r.p).all()
    r['q']=bh(r.p)
    r['modo']=mode;r['modelo']=tag;r['region']=reg;r['uniprot']=u.loc[xx.columns].to_numpy();r['proteina']=xx.columns
    r['puesto']=stats.rankdata(-r.r,method='min')
    r['m']=len(r)
    results.append(r)
    for k in ['NRN1','SNP25','CD47','GATM']:
     if k not in xx:continue
     z=v.copy();z['prueba']=xx[k];s=regress(z,'rad','prueba',feats)
     j=r.loc[r.proteina.eq(k)].iloc[0]
     assert all(np.isclose(s[q],j[q]) for q in ['p','r','se','b','li','ls','mejora'])
    summ.append(dict(region=reg,modelo=tag,modo=mode,n=len(f),m=len(r),q05=r.q.le(.05).sum(),q05_pos=(r.q.le(.05)&r.b.gt(0)).sum(),min_p=r.p.min()))
  print(reg,len(y.columns),flush=True)
 g=pd.concat(results,ignore_index=True)
 save(pd.DataFrame(summ),'uw_universo')
 g.to_parquet(C/'uw_panel.parquet',index=False)
 return g
def combine(g):
 out=[]
 for (mode,tag),f in g.groupby(['modo','modelo']):
  for regs,key in [(['SMTG','HIPP','IPL','CAUD'],'cuatro'),(['SMTG','HIPP','IPL'],'tres'),(['SMTG','HIPP'],'dos')]:
   v=f[f.region.isin(regs)]
   a=v.pivot(index='uniprot',columns='region',values=['n','b','p','q','se','r','mismos','mejora','puesto']).dropna()
   assert (v.groupby('uniprot').proteina.nunique()<=1).all()
   name=v.groupby('uniprot').proteina.first().loc[a.index]
   pos=(a.b>0).sum(axis=1)
   ok=(pos==len(regs))|(pos==0)
   p=np.where(ok,a.p.max(axis=1),1)
   res=pd.DataFrame(dict(regiones=key,modo=mode,modelo=tag,uniprot=a.index,proteina=name.values,m=len(a),positivas=pos.to_numpy(),
     min_b=a.b.min(axis=1).to_numpy(),media_b=a.b.mean(axis=1).to_numpy(),max_b=a.b.max(axis=1).to_numpy(),
     min_r=a.r.min(axis=1).to_numpy(),media_r=a.r.mean(axis=1).to_numpy(),max_r=a.r.max(axis=1).to_numpy(),
     p_union=p,q_union=bh(p),bonf=np.minimum(1,p*len(p)),q_max=a.q.max(axis=1).to_numpy(),estable=(a.mismos==a.n).all(axis=1).to_numpy()))
   res['puesto_p']=stats.rankdata(p,method='min');res['puesto_r']=stats.rankdata(-res.min_r,method='min')
   for k in regs:
    res['b_'+k]=a.b[k].to_numpy()
    res['r_'+k]=a.r[k].to_numpy()
    res['p_'+k]=a.p[k].to_numpy()
   out.append(res)
 t=pd.concat(out,ignore_index=True)
 t.to_parquet(C/'uw_conjunta.parquet',index=False)
 return t
def main():
 g=standard_scan();t=combine(g)
 sub=t[(t.regiones.isin(['tres','cuatro']))&(t.modelo.isin(['crudo','base','patologia']))&((t.puesto_p<=25)|(t.puesto_r<=25)|t.proteina.isin(SPECIAL))]
 save(sub,'uw_candidatos');save(g[g.proteina.isin(SPECIAL)],'uw_proteinas')
 s=t[(t.regiones=='cuatro')&t.modelo.eq('crudo')&t.modo.eq('relativa')]
 print(report(s.sort_values('p_union').head(9),'proteina positivas m puesto_p min_b max_b min_r p_union q_union estable',6))
 print(report(t[t.regiones.eq('cuatro')&t.proteina.eq('NRN1')&t.modo.isin(['relativa','ajustada'])],'modo modelo positivas m puesto_p puesto_r min_r p_union q_union',5))
if __name__=='__main__':main()
