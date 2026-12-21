from elm_perfiles import *
from gvd_traslado import protein_fit
from scipy.optimize import linear_sum_assignment as lsa
TRIO=['SLC25A3','SLC25A4','SLC25A5'];CINCO=TRIO+['SLC25A1','SLC25A11']
SEIS=CINCO+['SLC25A12']
GENREF={'trio':TRIO,'cinco':CINCO,'seis':SEIS}
@lru_cache(None)
def inner():
 d=pd.read_csv(F/'uniprot_human_20261220.tsv.gz',sep='\t',low_memory=False)
 d.columns=['ac','g','len','mass','cc','mf','bp','trans','kw','loc']
 d=d[d.g.notna()&~d.g.duplicated(keep=False)].set_index('g')
 p=panels().copy()
 p['interna']=p.mit&(d.kw.str.contains('Mitochondrion inner membrane',na=False)|d.cc.str.contains('GO:0005743',na=False))
 p['trans_interna']=p.interna&p.tm
 p['atp5']=p.index.str.startswith('ATP5')&p.mit
 p['slc25']=p.index.str.match(r'^SLC25A[0-9]+$')
 p['mit_no_slc']=p.mit&~p.slc25
 p['oxidativa']=p.index.str.match(r'^(NDUF|SDH[ABCD]$|UQCR|CYC[1S]|COX[45678]|ATP5)')&p.mit
 p['lon']=np.log(d['len'])
 p['ARNt']=p.index.str.match(r'^[A-Z]ARS1$|^EPRS1$|^GARS1$|^KARS1$|^AIMP[123]$|^QARS1$')
 p['clatrina']=p.index.str.match(r'^CLT[ACB]$|^CLTCL1$|^AP2[A-Z]\d?$')
 return p
def match(x,r,nr=3):
 abundance=x.mean(axis=0)
 p=inner().reindex(x.columns)
 I=pd.Index([g for g in r if g in x])
 if len(I)!=len(r):return []
 a=p[p.trans_interna.eq(True)&p.slc25.eq(False)].index
 if len(a)<nr*len(I):return []
 q=a.union(I)
 z=np.column_stack([st(abundance[q]),st(p.loc[q,'lon'])])
 d=stats0(z[q.get_indexer(I)],z[q.get_indexer(a)])
 ii,jj=lsa(np.repeat(d,nr,axis=0))
 assert len(ii)==nr*len(I)
 return list(a[jj])
def stats0(a,b):
 return (((a[:,None]-b[None,:])**2)*[1.,.25]).sum(2)
def flux(x,full=False,selection=None):
 p=inner().reindex(x.columns).dropna(subset=['mit'])
 g=p.index
 base={key:list(p.index[p[key].eq(True)&p.slc25.eq(False)]) for key in ['mit','interna','trans_interna','atp5','oxidativa','syn_plus','resp','neuronal','ARNt','clatrina']}
 base['resto']=list(g[p.mit.eq(False)])
 base['presin']=list(g.intersection(accessions().reindex(REFS['Pre']).dropna().to_list()))
 out={};cv={}
 def add(n,a,b=None):
  if not a or b is not None and not b:return
  q=x[a].mean(axis=1)
  if b is not None:
   bb=sorted(set(b)-set(a))
   if len(bb)<3:return
   q=q-x[bb].mean(axis=1)
  else:bb=[]
  out[n]=q;cv[n]=dict(numerador=len(a),denominador=len(bb))
 au={'mit':base['mit'],'interna':base['interna'],'atp5':base['atp5'],'oxidativa':base['oxidativa'],'ARNt':base['ARNt'],'clatrina':base['clatrina']}
 for k,r in au.items():
  if len(r)<3:continue
  for den in ['resto','presin','syn_plus','mit']:
   if k==den:continue
   add(k+'_'+den,r,base[den])
 panel={'SLC25_disponibles':sorted(p[p.slc25.eq(True)].index.tolist())}
 for k,l in list(GENREF.items())+[(a,[a]) for a in SEIS]:
  a=g.intersection(l).tolist()
  if not a:continue
  panel[k if len(a)==len(l) else k+'_incompleto']=a
 for key,num in panel.items():
  if 'disponibles' in key and len(num)<2:continue
  add(key,num)
  for nm in ['mit','interna','trans_interna','atp5','oxidativa','syn_plus','presin','resto']:
   if not full and nm not in ['mit','interna','atp5','presin']:continue
   add(key+'_'+nm,num,base[nm])
  if full or key=='trio':add(key+'_pareado',num,match(x,num))
 return pd.DataFrame(out),cv
def measure(x,case):
 d=diffmat(x.T.to_numpy(),case)
 n=nulo(len(case),sum(case))
 obs=d.b.values
 d['p_perm']=(np.abs(n@x.values)>=abs(obs)-1.e-10).mean(axis=0)
 d['q_perm']=bh(d.p_perm);d.index=x.columns
 return d
def source_check():
 e=elm()
 out=[];genes=[];cov=[]
 for k in ORD:
  v,m,gn=extract(k,'ac')
  v=v.loc[e.clave].T
  v.columns=e.index
  p,cv=flux(v,True)
  t=measure(p,m).join(pd.DataFrame(cv).T).assign(tabla=k)
  out.append(t.rename_axis('senal').reset_index())
  z=inner().reindex(e.index)
  bg=z.index[z.mit_no_slc.eq(True)]
  a=v[bg].mean(axis=1)
  r=measure(v[bg.union(pd.Index(SEIS))].sub(a,axis=0),m)
  r['rank']=r.b.rank();r['mit']=True;r['tabla']=k
  genes.append(r.rename_axis('gen').reset_index())
  for label,qs in GENREF.items():cov.append(dict(tabla=k,panel=label,genes=' '.join(match(v,qs))))
 t=pd.concat(out);save(t,'elm_transporte_fuente')
 q=pd.concat(genes);save(q,'elm_transporte_genes')
 save(cov,'elm_fondo')
 return t
def checkall():
 res=[];sensitivity=[];gvd=[]
 for k in ALL_H:
  d,x,cc=data0(k);q=genes(x,mapped(k,x)['completa'])
  s,cv=allscores(q,True);t,cvt=flux(q)
  q=pd.concat([s,t],axis=1);cv.update(cvt)
  assert q.columns.is_unique
  # Proyecciones lineales de diferencias BA37−BA6 no son abundancias para buscar controles de abundancia.
  if k=='BA37-BA6':q=q.drop(columns=[v for v in q if 'pareado' in v])
  names={g:'d_'+g for g in q}
  u=d.join(q.rename(columns=names))
  for how in ['local','balance','celula','sinapsis','cel_sin','amplio','mito']:
   h=cleanfit(u,cc[how],lot=k not in UW)
   if h is None:continue
   w,Z,fr=h
   y=w[list(names.values())].values
   assert np.isfinite(y).all()
   v=run_matrix(y,w.libre.to_numpy(dtype=float),Z)
   for i,key in enumerate(q):
    r=v.iloc[i]
    rr=dict(area=k,modelo=how,senal=key,n=len(w),n1=w.libre.sum(),**cv[key],**routine(r,None))
    if k in PRIM_H and how=='local' and key in PRF+['trio_mit','mit_presin','mit_resto']:
     groups=w.groupby('lote').indices if k not in UW else None
     rr.update(permute(y[:,i],w.libre,Z,groups,23410+ALL_H.index(k),B=29999))
    res.append(rr)
  print(k,len(t.columns),len(s.columns),[u for u in TRIO if u in t],flush=True)
 a=pd.DataFrame(res);a['q']=bh(a.p.fillna(1))
 for signal,sz in [(PRF,12),(['trio_mit'],4),(['mit_presin','mit_resto'],8)]:
  for how in ['local','cel_sin']:
   sel=a.area.isin(PRIM_H)&a.modelo.eq(how)&a.senal.isin(signal)
   n=sel.sum();assert n<=sz
   if n:a.loc[sel,'holm_familia']=holm(list(a.loc[sel,'p'])+[1.]*(sz-n))[:n]
 save(a,'elm_cognicion')
 pat=[]
 for k in PRIM_H+['BA37-BA6']:
  d,x,cc=data0(k);q=genes(x,mapped(k,x)['completa'])
  v=pd.concat([allscores(q)[0],flux(q)[0]],axis=1)
  keys=[i for i in v if i in PRF+['trio_mit','mit_presin','mit_resto','trio','SLC25_disponibles_mit']]
  d=d.join(v[keys])
  for var in (['mapt','appAB'] if k in ['rosmap','banner'] else ['tau354','APP17solo']):
   z0=[j for j in cc['local'] if j!=var]+['libre']
   for s in keys:
    z=protein_fit(d,z0,var,s,k not in UW)
    if z:pat.append(dict(area=k,senal=s,predictor=var,**z))
 p=pd.DataFrame(pat);p['q']=bh(p.p);save(p,'elm_patologia')
 return a
if __name__=='__main__':
 t=source_check()
 print(t[t.senal.isin(['trio_mit','trio_interna','trio_atp5','trio_pareado','mit_presin'])][['tabla','senal','denominador','b','arit','p_perm']].round(5).to_string(index=False),flush=True)
 v=checkall()
 print(v[v.area.isin(PRIM_H)&v.modelo.eq('local')&v.senal.isin(PRF+['trio_mit','mit_presin'])][['area','senal','r','p','holm_familia','q']].round(4).to_string(index=False))
