from uw_nerve import *
from scipy.special import comb
from scipy.stats import rankdata
def l2(region):
 r=REGIONS[region]
 p=next(C.glob('uw_HuAD-Clean-'+r+'-*.csv'))
 assert digest(p)==p.with_name(p.name+'.origen.tsv').read_text(encoding='UTF8').splitlines()[1].split('\t')[2]
 a=pd.read_csv(p,low_memory=False)
 a.columns=a.columns.str.replace(' TotalAreaFragment','')
 tbl=book()[list(REGIONS).index(region)]
 ids=pd.DataFrame(tbl[1:],columns=tbl[0])['Sample Label']
 qc=a.columns[3:].difference(ids)
 assert len(ids)+len(qc)==len(a.columns)-3 and (qc.str.startswith('HAD')|qc.str.contains('RPR')).all()
 a=a.loc[a.Protein.str.startswith('sp|')&~a.Peptide.duplicated(keep=False)].copy().reset_index(drop=True)
 numbers=a[list(ids)+list(qc)].to_numpy(float)
 v=np.log2(np.where(numbers>0,numbers,np.nan))
 meta=pd.DataFrame({'secuencia':a.Peptide,'prot':a.Protein.str.split('|',regex=False).str[1],'nC':a.Peptide.str.count('C'),'largo':a.Peptide.str.len(),'nombre':a.Peptide.map(MAPP)})
 meta['np']=meta.groupby('prot').prot.transform('size')
 meta['abundancia']=np.nanmedian(v[:,:len(ids)],axis=1)
 meta['missing']=np.sum(np.isnan(v[:,:len(ids)]),axis=1)
 return meta,v[:,:len(ids)],v[:,len(ids):],np.array(qc.str.contains('RPR'))
def metrics(reg):
 d,_,_=merged(reg)
 d=d.copy()
 m,v,q,ref=l2(reg)
 rows=[];chk=[];qc=[]
 ix=m[m.prot.eq('Q9NPD7')]
 for j,t in ix.iterrows():
  s=t.nombre
  a=v[j,:]
  b=q[j]
  assert np.all(np.isnan(a)==d[s].isna())
  d['raw'+s]=a
  c=d[s]-a
  g=c.groupby(d.lote).transform('mean')
  chk.append(dict(region=reg,estimador=s,n=(~np.isnan(a)).sum(),r=pd.Series(a).corr(d[s]),mediana=np.nanmedian(a),
    percentil=(m.abundancia<np.nanmedian(a)).mean(),sddif=c.std(),sd_menor=(c-g).std(),corr_mediana=c.corr(pd.Series(np.nanmedian(v,axis=0)))))
  for key,k in [('regional',ref),('externa',~ref)]:
   rel=q[:,k]-np.nanmedian(q[:,k],axis=0)
   similar=(abs(m.abundancia-t.abundancia)<=.5)&(m.np>=2)&(m.missing<=1)&np.isfinite(rel).all(axis=1)
   compare=rel[similar].std(axis=1,ddof=1)
   sd=np.nanstd(rel[j],ddof=1)
   qc.append(dict(region=reg,estimador=s,familia=key,n=k.sum(),presentes=np.isfinite(b[k]).sum(),media=np.nanmean(b[k]),sd=np.nanstd(b[k],ddof=1),
      sd_norm=sd,referencias=similar.sum(),mediana_control=np.median(compare),percentil=np.mean(compare<=sd)))
 d['rawN1']=(d.rawN1a+d.rawN1b)/2
 d['tot']=np.nanmedian(v,axis=0)
 d['det']=np.mean(np.isfinite(v),axis=0)
 d['nB']=d.N2-d.N1;d['nA']=d.rawN2-d.rawN1
 d['nA_a']=d.rawN2-d.rawN1a
 d['nA_b']=d.rawN2-d.rawN1b
 d['nA3']=d.rawN2-d.rawN3 if 'rawN3' in d else np.nan
 d['nA_inferior']=d.rawN2.fillna(d.rawN2.min())-d.rawN1
 d['nA_superior']=d.rawN2.fillna(d.rawN2.max())-d.rawN1
 d['rN1']=d.N1-d.PRE
 d['rN2']=d.N2-d.PRE
 d['rN1a']=d.N1a-d.PRE
 if 'N3' in d:d['rN3']=d.N3-d.PRE
 u=d[d.alta].copy()
 z=pd.get_dummies(u.lote,prefix='LOTE',drop_first=True,dtype=float);u=u.join(z)
 age=['edad','mujer'];ab=age+['APP17','TauSeg']
 for label,a,adj in [('crudo',u,[]),('lote',u,list(z)),('edad_sexo',u,age),('local',u,ab),('origen',u,age+['cohorte']),
  ('ACT',u[u.cohorte==1],[]),('B3',u[u.bcat==3],[]),('B3_ACT',u[u.bcat.eq(3)&u.cohorte.eq(1)],[]),
  ('calidad',u,['tot','det']),('lote_calidad',u,list(z)+['tot','det']),('lote_edad',u,list(z)+age),
  ('lote_cohorte',u,list(z)+age+['cohorte']),('inden',u,['rawN1','tot']),('inden_local',u,['rawN1','tot']+ab),
  ('origen_B3',u[u.bcat==3],['cohorte'])]:
  for key in ['nA','nB','nA_a','nA_b','nA3','nA_inferior','nA_superior','rN1','rN1a','rN2','rN3','rawN2','rawN1','tot','det']:
   if key not in a or key in adj or a[key].notna().sum()<8:continue
   r=effect(a,key,adj)
   if r is not None:rows.append(dict(region=reg,modelo=label,estimador=key,**r))
 out=[]
 for key in ['nA','nB','rN2','rN1']:
  for selector in ['excluir','dentro']:
   bs=[]
   for b in sorted(u.lote.unique()):
    t=u[u.lote.eq(b) if selector=='dentro' else u.lote.ne(b)]
    a=t.groupby('rad')[key].mean()
    if a.notna().sum()==2:bs.append(a[1]-a[0])
   out.append(dict(region=reg,estimador=key,criterio=selector,n=len(bs),positivos=sum(t>0 for t in bs),minimo=min(bs),maximo=max(bs)))
 return d,m,v,q,ref,[rows,chk,qc,out]
def basic():
 o=[[],[],[],[]]
 for reg in ['HIPP','SMTG','IPL']:
  a=metrics(reg)
  for t,b in zip(o,a[-1]):t+=b
 for k,l in zip(['modelos','niveles','tecnico','lote'],o):save(l,'uw_n2_'+k)
 print(report(pd.DataFrame(o[0]).query("estimador=='nA' and (region=='HIPP' or modelo in ['crudo','lote','local'])"),'region modelo n1 n0 b li ls p',3))
 print(report(pd.DataFrame(o[2]).query("estimador=='N2' or region=='HIPP'"),None,3))
 print(report(pd.DataFrame(o[3]).query("estimador=='nA'"),None,3))
if __name__=='__main__':basic()
