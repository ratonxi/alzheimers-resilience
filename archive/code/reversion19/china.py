from regionales import *
from pathlib import PureWindowsPath
def p721(k,sensitive=False):
 p=next(C.glob(f'pride_072*{k}_matrix.tsv'))
 assert digest(p)==p.with_name(p.name+'.miembro.tsv').read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
 a=pd.read_csv(p,sep='\t',low_memory=False)
 uu=pd.read_csv(next(F.glob('PXD072*.tsv')),sep='\t')
 a.columns=[PureWindowsPath(j).stem if j.endswith('mzML') else j for j in a.columns]
 uu.index=uu['comment[data file]'].map(lambda x:PureWindowsPath(x).stem)
 assert set(uu.index)<=set(a.columns)
 assert uu['characteristics[pooled sample]'].eq('pooled').all() and uu['source name'].nunique()==6
 assert uu.groupby('source name')['comment[technical replicate]'].nunique().eq(2).all()
 if k=='pg':
  v=a.set_index('Protein.Group')[uu.index].T
  assert v.columns.is_unique
 else:
  from uw_nerve import MAPP
  sub=a[a['Protein.Group'].eq(NR)]
  v=sub[uu.index].T
  v.columns=[MAPP[q['Stripped.Sequence']]+'_'+str(q['Precursor.Charge']) for _,q in sub.iterrows()]
 raw=np.log2(v.where(v>0.))
 g=uu['source name']
 group=uu['characteristics[disease]'].eq('normal').astype(float)
 assert group.groupby(g).nunique().eq(1).all()
 yy=group.groupby(g).mean()
 z=raw.loc[:,(raw.groupby(g).count().gt(0).all(axis=0) if sensitive else raw.notna().all(axis=0))]
 y=z.groupby(g).mean()
 err=z.groupby(g).std().mean()
 return y,yy,err
def run():
 x,g,e=p721('pg');q,h,f=p721('pr')
 assert g.equals(h)
 raw=relative(x)
 t=pd.concat([raw,q],axis=1)
 for k in q:t[k+'_PRE']=q[k]-raw.PRE
 b=t[g.eq(1)].mean()-t[g.eq(0)].mean()
 p,n=blocked(pd.DataFrame(dict(plex=['u']*len(g)),index=g.index),t,g)
 assert n==20
 se=t.groupby(g).std()
 sm=pd.DataFrame(dict(senal=t.columns,n_mezclas=6,personas=12,n_asig=n,b=b.values,cambio=(100*(2**b-1)).values,p_perm=p,
          sd_vivos=se.loc[1].values,sd_ad=se.loc[0].values))
 sm=sm.rename(columns={'sd_vivos':'sd_control'})
 save(sm,'china_mezclas')
 qp,hp,fp=p721('pr',True)
 if qp.shape[1]:
  combined=pd.concat([qp,qp.sub(raw.PRE,axis=0).add_suffix('_PRE')],axis=1)
  diff=combined[g.eq(1)].mean()-combined[g.eq(0)].mean()
  pp0,n0=blocked(pd.DataFrame(dict(plex=['u']*len(g)),index=g.index),combined,g)
  save(pd.DataFrame(dict(senal=combined.columns,b=diff.values,p_perm=pp0,n_asig=n0,cambio=(100*(2**diff-1)).values)),'china_sensibilidad')
 print(report(sm,'senal b cambio p_perm sd_control sd_ad',3))
 reportqc=pd.DataFrame([dict(n_prot=len(x.columns),n_nr=1,mediana=e.median(),sd_NR=e[NR],percentil=(e<e[NR]).mean(),tramos=q.shape[1])])
 save(reportqc,'china_control')
 b=x[g.eq(1)].mean()-x[g.eq(0)].mean()
 pp=pd.DataFrame(dict(uniprot=b.index,b=b.values,sd_tecnica=e.reindex(b.index).values))
 pp.to_parquet(C/'china_b.parquet',index=False)
if __name__=='__main__':run()
