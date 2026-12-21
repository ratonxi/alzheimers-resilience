from praga import *
from uw_proteoma import run_matrix
from scipy.linalg import block_diag
from functools import reduce
from itertools import product
REF_ACC = {'PRE':['P17600','Q92777','P21579','P61764'],'VES':['P08247','P63027','Q7L0J3','P60880'],
 'POST':['P78352','Q15700','Q86YM7','O14490'],'AMPA':['P42261','P42262','P42263'],
 'CONTACT':['Q9ULB1','Q8N2Q7','Q9P2S2'],'NPTX':['Q15818','P47972','O95502'],'TIS':['P13591','P08247','Q7L0J3','P78352']}
NR='Q9NPD7'
def relative(x):
 a=pd.DataFrame({'NRN1':x[NR]})
 for k,ls in REF_ACC.items():
  if not set(ls)<=set(x):continue
  a[k]=x[ls].mean(axis=1,skipna=False)
  a['R_'+k]=a.NRN1-a[k]
 return a
def plex_stats(data,group):
 g=group.astype(float)
 w=g-g.groupby(data.plex).transform('mean')
 return w/(w@w)
def blocked(data,y,g):
 # Exact conditional randomization under exchangeability given TMT mass-tag plex.
 x=y.to_numpy(float)
 gr=g.astype(float)
 s0=plex_stats(data,gr)@x
 products=[];var=0.
 for j in sorted(data.plex.unique()):
  z=data.plex==j
  a=x[z];m=int(gr[z].sum());n=len(a)
  assert 0<m<n
  ii=np.array(list(combinations(range(n),m)))
  mat=a-a.mean(axis=0)
  products.append(mat[ii].sum(axis=1));var+=m*(n-m)/n
 tail=reduce(lambda a,b: (a[:,None,:]+b[None,:,:]).reshape((-1,a.shape[-1])),products)/var
 return (abs(tail)>=abs(s0)-1.e-10).mean(axis=0),len(tail)
def prg():
 data,v,x=base_book()
 t=table('peptide_MD')
 s=t[t.ProteinID.eq(NR)]
 bt=x[x.notna().all(axis=1)]
 assert bt.min().min()>0
 q=np.log2(bt.T)
 h=relative(q)
 a0=s[s.Peptide.eq('LGDSMANYPQGLDDK')]
 assert len(a0)==1
 h['N1a']=np.log2(a0[data.raw].values[0])
 h['N1a_PRE']=h.N1a-h.PRE
 rows=[];alls=[]
 for tag,gr1,gr0 in [('C_AD',['Ctrl'],['AD']),('C_todos',['Ctrl'],['AD','AD+M']),('M_AD',['AD+M'],['AD']),('C_M',['Ctrl'],['AD+M'])]:
  d=data[data.label.isin(gr1+gr0)].copy()
  d['grupo']=d.label.isin(gr1).astype(float)
  a=h.loc[d.index].dropna(axis=1)
  fit=pd.concat([d,a,pd.get_dummies(d.plex,prefix='l',drop_first=True,dtype=float)],axis=1)
  zz=[k for k in fit if k.startswith('l_')]
  keys=[q for q in ['NRN1','R_PRE','R_AMPA','N1a_PRE'] if q in a.columns]
  block=tag!='C_todos'
  if block:
   p,ncomb=blocked(d,a[keys],d.grupo)
   pp=dict(zip(keys,p))
  for signal in list(a.columns):
   for j,adj in [('plex',zz),('crudo',[]),('covariable',zz+['PRE'])]:
    if j=='covariable' and signal not in ['N1a','NRN1']:continue
    u=regress(fit,'grupo',signal,adj)
    if j=='plex':
     assert abs(u['b']-plex_stats(d,d.grupo)@fit[signal])<1.e-7
    gets=block and signal in keys and j=='plex'
    rows.append(dict(hip='Praga',contraste=tag,senal=signal,modelo=j,n1=int(d.grupo.sum()),n0=int(len(d)-d.grupo.sum()),**u,**scale(u,np.log(2)),p_exacto=pp[signal] if gets else np.nan,n_asig=ncomb if gets else np.nan))
  for mode in ['tejido','resta','ajusta']:
   z=q.loc[d.index];adj=zz.copy()
   if mode!='tejido':z=z.drop(columns=REF_ACC['PRE'])
   if mode=='resta':z=z.sub(fit.PRE,axis=0)
   if mode=='ajusta':adj.append('PRE')
   res=run_matrix(z.values,d.grupo,matrix(fit,adj))
   res['uniprot']=z.columns
   res['gen']=v.Gene.loc[z.columns].to_numpy()
   res['q']=bh(res.p)
   res['puesto_r']=stats.rankdata(-res.r,method='min')
   res['m']=len(res);res['modo']=mode;res['contraste']=tag
   alls.append(res)
 p=pd.concat(alls,ignore_index=True);p.to_parquet(C/'praga_contrastes.parquet',index=False)
 save(p[p.uniprot.eq(NR)|p.q.lt(.05)],'praga_panel')
 r=pd.DataFrame(rows);save(r,'praga_nr')
 print(report(r[(r.modelo=='plex')&r.senal.isin(['NRN1','R_PRE','N1a_PRE','R_AMPA','PRE'])],'contraste senal n1 n0 cambio cambio_li cambio_ls r p p_exacto',4))
 print(report(p[p.uniprot.eq(NR)],'contraste modo puesto_r m q',3))
if __name__=='__main__':prg()
