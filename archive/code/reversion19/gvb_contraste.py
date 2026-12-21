from gvb_matriz import *
from gvd_paneles import upan,read_raw,ind,gr,STRUCT,UNIU
from ovillos_tests import signs
from itertools import combinations,permutations
@lru_cache(None)
def external():
 m,e=read_raw();a,b,c,d=ind(m)
 z=e.loc[np.r_[a,b,c,d]].dropna(axis=1)
 x=(z.loc[a].mean()-z.loc[b].mean()+z.loc[c].mean()-z.loc[d].mean())/2
 v=gr()[STRUCT].join(x.rename('ovillo'),how='outer')
 return v
@lru_cache(None)
def panels():
 m=upan().drop(columns=['ln_aa']).copy()
 d=pd.read_csv(F/'uniprot_human_20261220.tsv.gz',sep='\t',low_memory=False)
 d.columns=['ac','g','len','mass','cc','mf','bp','trans','kw','loc']
 d=d[d.g.notna()&~d.g.duplicated(keep=False)].set_index('g').reindex(m.index)
 m['aa_transport']=d.mf.str.contains('amino acid transmembrane transporter|amino acid:sodium symporter|amino acid antiporter|amino acid transporter',case=False,na=False)|d.bp.str.contains('amino acid (?:transmembrane )?transport',case=False,na=False)
 m['slc']=m.index.str.match(r'^SLC[0-9]')
 m['5G_K']=m.index.isin(['RPS12','RPL15','RPL24','BYSL','LTV1'])
 m['4glia']=m.index.isin(['GFAP','OLIG1','OMG','AQP4'])
 return m
def slope(v,x):
 return (x[v.index].values@st(v))/(len(v)-1)
def human(x,gn,pred=[]):
 h=external()
 y=h.loc[h.index.isin(gn),['ovillo']+pred].dropna()
 z=y.ovillo.copy()
 if pred:
  w=np.column_stack([np.ones(len(y)),st(y[pred])])
  z-=w@np.linalg.lstsq(w,z,rcond=None)[0];assert abs(w.T@z).max()<1.e-7
 return z
def matrices(x,todo=True):
 prof=external();cats=panels();w={};meta=[]
 def put(g,name,kind,transform='slope'):
  q=g.dropna();assert q.index.is_unique
  if len(q)<12 or q.std()<1e-10:return
  if transform=='diff':
   yes=q.eq(True);n=yes.sum()
   if n<3 or len(q)-n<3:return
   r=yes.astype(float)/n-(~yes).astype(float)/(len(q)-n)
  else:r=pd.Series(st(q)/(len(q)-1),index=q.index);n=len(q)
  w[name]=r;meta.append(dict(firma=name,familia=kind,genes=n,fondo=len(q)))
 inds=x.columns
 for j in STRUCT:put(prof[j].reindex(inds),j,'lugar')
 for name,pred in [('todos',[]),('SP',['SP']),('cuatro',STRUCT)]:
  z=human(x,inds,pred)
  if pred:put(prof.ovillo.reindex(z.index),'ovillo_crudo_'+name,'ovillo_sens')
  put(z,'ovillo_'+name,'ovillo')
 if todo:
  p=cats.reindex(inds);removals={'4glia':p['4glia'].eq(True),'MAPT':p.index=='MAPT','rib':p.rib.eq(True),'glia_rib_tau':p[['rib','4glia']].eq(True).any(axis=1)|(p.index=='MAPT')}
  for tag,k in removals.items():
   left=inds[~k]
   put(prof.SP.reindex(left),'SP_sin_'+tag,'lugar_sens')
   put(human(x,left),'ovillo_sin_'+tag,'ovillo_sens')
   put(human(x,left,STRUCT),'ovillo_aj_sin_'+tag,'ovillo_sens')
  df=cats.loc[cats.index.intersection(inds)]
  for k in df:
   put(df[k],'UP_'+k,'uniprot','diff')
 weights=pd.DataFrame(w,index=inds).fillna(0.)
 assert weights.sum().abs().max()<1.e-8
 return x@weights,pd.DataFrame(meta).set_index('firma'),weights
@lru_cache(None)
def balanced():
 n=7;k=np.array(list(combinations(range(2*n),n)))
 m=np.ones((len(k),2*n))*-1
 m[np.arange(len(k))[:,None],k]=1.
 return m/n
def block(d):
 # Agrupa solo por lote. Intercambio condicionado a que los 14 valores por lote sean independientes bajo H0.
 x,y=[d.xs(j,level='batch').values for j in [1,2]]
 r=balanced()
 assert x.shape==y.shape and x.shape[0]==14
 a=r@x;b=np.sort(r@y,axis=0)
 s=x[1::2].mean(0)-x[0::2].mean(0)+y[1::2].mean(0)-y[0::2].mean(0)
 out=[]
 for j in range(len(s)):
  t=abs(s[j])-1e-11
  n=len(a)
  if t<=0:out.append(1.)
  else:out.append((np.searchsorted(b[:,j],-t-a[:,j],side='right').sum()+(n-np.searchsorted(b[:,j],t-a[:,j],side='left')).sum())/n**2)
 return np.array(out)
@lru_cache(None)
def reorder():return np.array(list(permutations(range(7))))
def perm_pair(z,y,pairs=7):
 assert len(z)==len(y)==pairs
 s=signs(pairs);A=np.asarray(z)[None,:]-np.asarray(y)[reorder()]
 obs=z.mean()-y.mean()
 assert np.allclose(A.mean(axis=1),obs)
 p=(np.abs(A@s.T/pairs)>=abs(obs)-1.e-11).mean(axis=1)
 return dict(p_min_orden=p.min(),p_max_orden=p.max(),min_positivos=(A>0).sum(axis=1).min(),max_positivos=(A>0).sum(axis=1).max(),min_sd=A.std(axis=1,ddof=1).min(),max_sd=A.std(axis=1,ddof=1).max())
def stats_set(d,cond,large):
 case=d.xs(cond,level='group');ctrl=d.xs('c',level='group')
 x=case-ctrl
 assert x.shape[0]==14
 g=x.groupby(level='rep').mean();n=len(g)
 mu=g.mean();sd=g.std();se=sd/np.sqrt(n)
 res=pd.DataFrame({'b':mu,'li':mu-stats.t.ppf(.975,n-1)*se,'ls':mu+stats.t.ppf(.975,n-1)*se,'sd':sd,'pt':2*stats.t.sf(abs(mu/se),n-1),'pos':(g>0).sum(),'min_omite':(g.sum()-g.max())/(n-1),'max_omite':(g.sum()-g.min())/(n-1)})
 for label,t in [('p7',g),('p14',x),('p_sem1',x.xs(1,level='batch')),('p_sem2',x.xs(2,level='batch'))]:
  p=signs(len(t))@t.values/len(t)
  res[label]=(abs(p)>=abs(t.mean()).values-1.e-11).mean(axis=0)
  if label.startswith('p_sem'):res[label[2:]]=t.mean()
 res['p_sin_parejas']=block(d)
 if large:
  test=case.groupby(level='rep').mean();ref=ctrl.groupby(level='rep').mean()
  names=STRUCT+['ovillo_todos','ovillo_SP','ovillo_cuatro','UP_aa_transport','UP_5G_K','UP_rib_cit','UP_syn_plus','UP_slc']
  aux=pd.DataFrame({k:perm_pair(test[k].values,ref[k].values) for k in names if k in res.index}).T
  res=res.join(aux)
 return res
def scan():
 rows=[];glist=[];sigs=[]
 for method,strict in [(m,False) for m in Q]+[(Q[0],True)]:
  z=scoped(method,strict)
  for cond in ['t','g']:
   d=z[z.index.get_level_values('group').isin(['c',cond])].dropna(axis=1)
   main=method==Q[0] and not strict
   t,meta,w=matrices(d,main)
   res=meta.join(stats_set(t,cond,main)).reset_index()
   for k,r in res.groupby('familia'):
    res.loc[r.index,'holm7_fam']=holm(r.p7)
    res.loc[r.index,'q7_fam']=bh(r.p7)
    res.loc[r.index,'holm14_fam']=holm(r.p14)
    res.loc[r.index,'holm_libre_fam']=holm(r.p_sin_parejas)
   res['metodo']=method;res['grupo']=cond;res['estricto']=strict
   rows.append(res)
   if main:
    genes=d.xs(cond,level='group')-d.xs('c',level='group')
    h=genes.groupby(level='rep').mean()
    q=h.mean()
    aux=pd.DataFrame({'b':q,'grupo':cond,'positivos':(h>0).sum(),'n':len(h),'sem1':genes.xs(1,level='batch').mean(),'sem2':genes.xs(2,level='batch').mean(),'media_ctrl':d.xs('c',level='group').mean()})
    aux=aux.join(external()).join(supp()[['msqrob','qmsqrob']])
    aux['pub_arm']=cond=='t'
    glist.append(aux.rename_axis('gen').reset_index())
    for k in STRUCT+['ovillo_todos','ovillo_SP','ovillo_cuatro']:
     u=w[k].ne(0)
     q=w.loc[u,k];s=genes[q.index].mean()
     for y in [s,aux.loc[s.index,'msqrob']]:
      if cond=='g' and y.name=='msqrob':continue
      v=pd.concat([q,y.rename('valor')],axis=1).dropna()
      sigs.append(dict(grupo=cond,origen='publicado' if y.name=='msqrob' else 'DIA',firma=k,genes=len(v),r=v[k].corr(v.valor),rho=v[k].corr(v.valor,method='spearman')))
 save(pd.concat(rows,ignore_index=True),'gvb_firmas')
 save(pd.concat(glist,ignore_index=True),'gvb_proteoma')
 save(sigs,'gvb_correlaciones')
 return pd.concat(rows,ignore_index=True)
if __name__=='__main__':
 t=scan()
 print(t[(t.grupo=='t')&(t.metodo==Q[0])&~t.estricto&(t.familia.isin(['lugar','ovillo'])|t.firma.isin(['UP_aa_transport','UP_5G_K','UP_rib_cit','UP_syn_plus','UP_slc']))][['firma','genes','b','sem1','sem2','p7','holm7_fam','p_sin_parejas','p_max_orden']].round(5).to_string(index=False))
