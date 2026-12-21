from par_validar import *
from pep_todo import hurst_path,qq
from vgf_wash import collect,book,REGIONS,l2
from tau_global import common
from collections import Counter
import re
CANON='SARM1 ATP8A1 MYH10 PLAA MAPK8IP3 VAC14 GFRA2 GRM2 SMPD3 FLT1 NAMPT NMNAT2 PLD3 ICAM1 WNK2 PLXNA1 TTC5 NF1 CDK16 NPTXR SORL1'.split()
@lru_cache(None)
def wanted():
 a=labels();refs=titles()
 refs.update(a[a.isin(CANON)].to_dict())
 return refs
def info_pos():
 z=pd.read_parquet(hurst_path(),filters=[('Master Protein Accessions','in',list(wanted()))])
 z=z[z.Confidence.eq('High')&z['# Protein Groups'].eq(1)&~z.Modifications.str.contains('Oxidation|Deamidated|Acetyl',na=False)].copy()
 z['ac']=z['Master Protein Accessions']
 z['gen']=z.ac.map(wanted())
 pos=z['Positions in Master Proteins'].str.extract(r'^(\S+) \[(\d+)-(\d+)\]$')
 z['inicio']=pd.to_numeric(pos[1],errors='coerce');z['fin']=pd.to_numeric(pos[2],errors='coerce')
 z=z[(z.ac==pos[0])&((z.fin-z.inicio+1)==z.Sequence.str.len())].copy()
 z.inicio=z.inicio.astype(int);z.fin=z.fin.astype(int)
 z['varias']=z['# Proteins'].gt(1)
 z['senal']=z.ac+'_'+z.inicio.astype(str)+'_'+z.fin.astype(str)
 assert z.groupby('senal').Sequence.nunique().max()==1
 return z
def select_segments(z):
 h=z.sort_values(['fin','inicio'],ascending=[True,False])
 sel=[]
 for ac,u in h.groupby('ac'):
  end=0
  for k in u.itertuples():
   if k.inicio>end:sel.append(k.senal);end=k.fin
 return sel
def chicago():
 z=info_pos()
 d=common('Chicago')
 y=np.log2(qq(z))
 assert y.index.equals(d.index)
 y=y.sub(d.med,axis=0)
 ref0=y.loc[d.ref].copy().set_axis(d.loc[d.ref,'lote'].to_numpy(),axis=0)
 y-=ref0.loc[d.lote].set_axis(y.index,axis=0)
 z['n']=y.loc[d.alta].count()
 z['total']=d.alta.sum()
 z=z.sort_values(['n','varias','# PSMs'],ascending=[False,True,False]).drop_duplicates('senal')
 z=z[z.n>0].sort_values(['gen','fin','inicio'],ascending=[True,True,False]).copy()
 x=y[z.index].copy()
 x.columns=z.senal.to_list()
 z=z[['gen','ac','inicio','fin','senal','n','total','varias','# PSMs','Sequence']].copy()
 out={}
 for name,u in zip(['BA37','BA6','BA37-BA6'],pairs(d.join(x))):
  t=mix(u)
  ref=pd.read_parquet(C/('gf_'+name+'.parquet'))
  assert np.allclose(t['libre'],ref.libre) and np.allclose(t.NRN1,ref.NRN1) and np.allclose(t.APP17solo,ref.APP17solo)
  out[name]=t[x.columns].reset_index(drop=True).copy()
 return z,out
def washington(region,z):
 d=collect(region)
 p=C/('uw_'+REGIONS[region]+'-pepGrp.batchadj.csv')
 a=pd.read_csv(p,index_col=0)
 tbl=book()[list(REGIONS).index(region)]
 ids=pd.DataFrame(tbl[1:],columns=tbl[0])['Sample Label']
 raw,signals,q,qidx=l2(region)
 qc=pd.read_parquet(C/('gf_'+region+'.parquet'))
 assert np.allclose(d.loc[d.alta,'NRN1'],qc.NRN1) and np.allclose(d.loc[d.alta,'rad'],qc.libre)
 names=pd.DataFrame({'original':a.index})
 names['ac']=names.original.str.extract(r'\|([A-Z0-9-]+)\|',expand=False)
 names=names[names.ac.isin(wanted())&~names.original.str.contains(', ')].copy()
 names['Sequence']=names.original.str.split(' @ ',regex=False).str[0].str.replace(r'\[.+?\]','',regex=True)
 m=names.merge(z[['ac','Sequence','senal']],on=['ac','Sequence'],validate='many_to_one')
 m['nrep']=m.groupby('senal').senal.transform('size')
 v={};v2={};nrep=0
 for s in m.itertuples():
  if s.nrep>1:nrep+=1;continue
  sig=a.loc[s.original,ids].astype(float).reset_index(drop=True).replace(0,np.nan)
  v[s.senal]=sig[d.alta].reset_index(drop=True)
  match=raw[raw.prot.eq(s.ac)&raw.secuencia.eq(s.Sequence)].index
  if len(match)==1:
   g=pd.Series(signals[match.item()]).loc[d.alta].reset_index(drop=True)
   v2[s.senal]=g
 x=pd.DataFrame(v);y=pd.DataFrame(v2)
 print(region,len(d),d.alta.sum(),len(m),nrep,x.shape,y.shape,flush=True)
 assert not v or len(x)==d.alta.sum()
 return x,y
def get_caches():
 z,x=chicago()
 print('Chicago',len(z),len(z.ac.unique()),flush=True)
 for reg in UW:
  a,b=washington(reg,z)
  x[reg]=a;x[reg+'_2']=b
 z=z.drop(columns=['Sequence'])
 for k,m in x.items():
  m.to_parquet(C/('crosspep_'+k+'.parquet'),index=False)
  z['n_'+k]=z.senal.map(m.count()).fillna(0).astype(int)
  z['all_'+k]=z['n_'+k]==len(m)
 base=z.n.eq(z.total)
 for key,mask in [('Chicago',base),('HIPP',base&z.all_HIPP),('seis',base&z[[f'all_{k}' for k in UW]].all(axis=1)),('dosniveles',base&z[[f'all_{k}' for k in UW+[r+'_2' for r in UW]]].all(axis=1))]:
  z[key]=z.senal.isin(select_segments(z[mask]))
 save(z,'pep_cruce')
 print(z.groupby('gen')[['Chicago','HIPP','seis','dosniveles']].sum().loc[lambda t:t.index.isin('PAFAH1B3 TRAPPC3 TXNRD1 ATAD1 ATP8A1 MYH10 SARM1 DBT VGF SCG2 PLCL2 UBA1'.split())].to_string())
if __name__=='__main__':get_caches()
