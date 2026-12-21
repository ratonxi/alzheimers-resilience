from r7_rab_lector import *
from r7_syp_ancho import contrasts0
from scipy.spatial.distance import cdist
OTHERKEY=list(dict.fromkeys(FIVE+RABS+['CNR1','RIMS1','RIMS2','GABBR2','VGLL3','STX1A','STX1B','ADCY1','GPHN','VGF','SST','SYT2','GRIN2A','NLGN2','NRXN3','GRIA4','RAB3GAP1','RAB3GAP2','SV2A','SV2B','CPLX1','CPLX2','PCLO','SLC6A1','ADCY2','SNAP91','SYN1','SYN2','CALM1','CDK5','NPTX2']))
def cmp(w,info,g):
 a=w.ambos.to_numpy();b=w.cero.to_numpy()
 n=len(a)
 v=b-a;change=v.mean()
 x=stats.t.ppf(.975,n-1)*stats.sem(v)
 r=b.mean()/a.mean()if a.mean()>0 else np.nan
 lo=taux(b.sum()-b,a.sum()-a)
 z=lo[np.isfinite(lo)]
 nonzero=v[v!=0]
 pp=stats.binomtest(int((v<0).sum()),len(nonzero)).pvalue if len(nonzero)else 1.
 return dict(**info,gen=g,n=n,sube=(v>0).sum(),baja=(v<0).sum(),empate=(v==0).sum(),ambos=a.mean(),cero=b.mean(),razon=r,delta=change,li=change-x,ls=change+x,
  sin_uno_min=z.min()if len(z)else np.nan,sin_uno_max=z.max()if len(z)else np.nan,signos=pp,p=wilc(v),t=stats.ttest_1samp(v,0.).pvalue if v.std()>1.e-10 else 1.)
def subsets(s,t):
 missing=~s.grupo.isin(t.loc[t.region.eq('ITG'),'grupo'])
 for (r,tech),w in s.groupby(['region','tipo']):
  yield r+'_'+tech,w
  if r=='MTG'and tech=='10Xv3.1':
   yield 'MTG_sin_ITG',w.loc[missing[w.index]]
 if 'region' in s:
  yield 'media_persona',s
  yield 'resto_sin_ITG',s[missing]
def paired(s,t,genes,scope):
 rows=[];dif=[];rng=np.random.default_rng(550226)
 for reg,w0 in subsets(s,t):
  a=t.loc[w0.pos,genes].to_numpy(dtype=float);b=t.loc[w0.neg,genes].to_numpy(dtype=float)
  u=t.u.loc[w0.pos].to_numpy();v=t.u.loc[w0.neg].to_numpy()
  tags=w0[['grupo','alta','region','tipo']].reset_index(drop=True).copy()
  for how in (['log','suma','deteccion']if reg in ['MTG_sin_ITG','ITG_10xV3.1_HT','media_persona']and scope=='base_3_0'else ['log']):
   def agg(X,d):
    if how=='log':vals=np.log1p(X*1.e4/d[:,None])
    elif how=='deteccion':vals=(X>0).astype(float)
    else:vals=X
    r=pd.DataFrame(vals,columns=genes)
    names=[tags.region,tags.tipo,tags.grupo,tags.alta]
    if how=='suma':o=r.groupby(names).sum().div(pd.Series(d).groupby(names).sum(),axis=0)*1.e4
    else:o=r.groupby(names).mean()
    return o.groupby(level=['grupo','alta']).mean()
   aa=agg(a,u);bb=agg(b,v)
   high=aa.index.get_level_values('alta')
   groups=[]
   for hi in [True,False]:
    mask=high==hi
    if mask.sum()<4:continue
    small=aa.loc[mask];low=bb.loc[mask]
    z=low-small;groups.append(z)
    info=dict(bloque=scope,region=reg,alta=hi,escala=how,pares=int((w0.alta==hi).sum()),personas=len(small))
    n=len(z);rep=rng.multinomial(n,[1/n]*n,4999)
    l,h,vc=ci(taux(rep@low.values,rep@small.values))
    for j,g in enumerate(genes):
     wr=pd.DataFrame(dict(ambos=small[g],cero=low[g]))
     rows.append(dict(**cmp(wr,info,g),li_ratio=l[j],ls_ratio=h[j]))
   if len(groups)==2:
    x,y=groups
    with warnings.catch_warnings():
     warnings.simplefilter('ignore',RuntimeWarning)
     p=stats.ttest_ind(x.values,y.values,axis=0,equal_var=False).pvalue
    dif.append(pd.DataFrame(dict(bloque=scope,region=reg,escala=how,n_alta=len(x),n_baja=len(y),gen=genes,delta_alta=x.mean().values,delta_baja=y.mean().values,p=np.nan_to_num(p,nan=1.))))
 return pd.DataFrame(rows),pd.concat(dif,ignore_index=True)
def near(t,g,z,idx,m):
 comp=[];alt=[]
 for region,allrows in subsets(z,t):
  if region in ['media_persona','resto_sin_ITG']:continue
  for high,w in allrows.groupby('alta'):
   if w.grupo.nunique()<4:continue
   x,y,mu,det=contrasts0(w,m,idx,g,t)
   valid=g.biotipo.eq('protein_coding')&~g.gen.isin(MARKS+FIVE+RABS)&~g.gen.str.startswith(('MT-','RPS','RPL'))&g.bp.gt(0)&(det>.001)&(mu>0)
   pool=np.flatnonzero(valid)
   A=np.c_[np.log2(g.bp[pool]),np.log2(det[pool]),np.log2(mu[pool])]
   for gene in list(dict.fromkeys(FIVE+RABS)):
    pos=np.flatnonzero(g.gen==gene)[0]
    if not g.bp[pos]>0 or mu[pos]<=0:continue
    b=np.log2([g.bp[pos],det[pos],mu[pos]])
    dd=cdist(A,b[None,:]).ravel()
    sel=pool[np.argsort(dd)[:75]]
    D=(y[:,pos]-x[:,pos])/mu[pos]
    bg=((y[:,sel]-x[:,sel])/mu[sel]).mean(axis=1)
    diff=D-bg
    pct=diff.mean();span=stats.sem(diff)*stats.t.ppf(.975,len(x)-1)
    rb=(2+bg.mean())/(2-bg.mean())
    rt=(2+D.mean())/(2-D.mean()) if D.mean()<2. else np.nan
    comp.append(dict(region=region,alta=bool(high),n=len(x),gen=gene,longitud=g.bp[pos],det=det[pos],longitud_ref=np.median(g.bp[sel]),det_ref=np.median(det[sel]),
     referencia=rb,observado=rt,ajustado=rt/rb if rb>0. else np.nan,delta=pct,li=pct-span,ls=pct+span,sube=(diff>0).sum(),baja=(diff<0).sum(),p=wilc(diff)))
 return pd.DataFrame(comp)
def main(cache,out):
 t=load_more(cache)
 s0=pd.read_parquet(cache/'seleccion_syp_3_0_base.parquet')
 genes=[x for x in OTHERKEY if x in t.columns]
 r0,d0=paired(s0,t,genes,'base_3_0')
 for key in ['p','signos','t']:
  i=r0.gen.isin(FIVE)
  r0.loc[i,'holm5_'+key]=r0.loc[i].groupby(['region','alta','escala'])[key].transform(holm)
  r0['holm_'+key]=r0.groupby(['region','alta','escala'])[key].transform(holm)
 i=d0.gen.isin(FIVE)
 d0.loc[i,'holm5']=d0.loc[i].groupby(['region','escala']).p.transform(holm)
 save(r0,'rab_pares',out);save(d0,'rab_interaccion',out)
 print(r0[r0.gen.isin(FIVE)&r0.region.eq('MTG_sin_ITG')&r0.escala.eq('log')&r0.alta][['gen','n','pares','razon','li_ratio','ls_ratio','p','holm5_p']].round(4).to_string(index=False),flush=True)
 g,v,idx,m=additional(t,cache)
 q=near(t,g,s0,idx,m)
 i=q.gen.isin(FIVE);q.loc[i,'holm5']=q[i].groupby(['region','alta']).p.transform(holm)
 save(q,'rab_similares',out)
 ss=[];dd=[]
 for k in ['sin_panel','alto','fino','mito','3_2','3_1','2_0','1_0']:
  lab=k+'_base'if k in ['3_2','3_1','2_0','1_0']else '3_0_'+k
  w=pd.read_parquet(cache/('seleccion_syp_'+lab+'.parquet'))
  rr,dt=paired(w,t,list(dict.fromkeys(FIVE+RABS[:12])),lab)
  ss.append(rr);dd.append(dt)
 save(pd.concat(ss,ignore_index=True),'rab_sensibilidad',out)
 save(pd.concat(dd,ignore_index=True),'rab_sens_interaccion',out)
if __name__=='__main__':
 from origenes import C,R
 main(C/'r7_auditoria',R)
