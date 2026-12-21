from ovillos_fijacion import *
from gvd_cotas import one,mass
from pride_lector import get
import hashlib
GVD_CONTR=['MAP1B','PRKCG','firma_BA9','firma_soma']
@lru_cache(None)
def verify_files():
 g=get('023199',r'(sample_metadata\.xlsx|^AllProteinGroups\.tsv$|^checksum\.txt$)',limit=210000000)
 checks=(F/'PXD023199_checksum.txt').read_text(encoding='UTF8').splitlines()
 for p in g:
  if p.name.endswith('checksum.txt'):continue
  line=[t for t in checks if p.name.split('_',1)[1] in t]
  assert len(line)==1 and hashlib.sha1(p.read_bytes()).hexdigest()==line[0].split()[-1]
 return True
def reference():
 v=new('7882576',3).get_sheet_by_index(0).to_python()
 t=pd.DataFrame(v[1:],columns=v[0]);gn=t.GENE.astype(str)
 u=t.loc[gn.str.fullmatch('[a-zA-Z0-9._-]+'),t.columns[3:8]].set_index('GENE').apply(pd.to_numeric,errors='coerce')
 u.columns=['GVD','AT8','q_GVD','q_AT8']
 return u.groupby(level=0).median()
@lru_cache(None)
def read_raw():
 verify_files()
 v=CalamineWorkbook.from_path(str(F/'PXD023199_sample_metadata.xlsx')).get_sheet_by_index(0).to_python()
 m=pd.DataFrame(v[1:],columns=v[0])
 assert m.sample_id.nunique()==len(m)==35 and m.exclude.eq('FALSE').all()
 path=F/'PXD023199_AllProteinGroups.tsv'
 with path.open('r',encoding='utf-8-sig') as f:
  head=next(f).rstrip('\r\n').split('\t')
  assert len(head)==56
  for s in f:
   row=s.rstrip('\r\n').split('\t')
   assert len(row)==len(head)+1 and row[-1]==''
 d=pd.read_csv(path,sep='\t',low_memory=False,index_col=False)
 ids=['Intensity_'+p for p in m.sample_id]
 assert len(d)==4977 and set(ids)==set(x for x in d if x.startswith('Intensity_'))
 assert (m.apply(lambda s:s['type'] in s.sample_id,axis=1)).all()
 d=d[d['Protein Decoy/Contaminant/Target'].eq('T')&d['Protein QValue'].lt(.01)].copy()
 gs=d.Gene.fillna('').str.split('|',regex=False).map(lambda y:y[0] if len(set(y))==1 and y[0] else None)
 gs=gs.where(gs.str.fullmatch('[A-Za-z0-9._-]+').fillna(False))
 assert d[ids].stack().min()>0
 e=np.log2(d[ids]).groupby(gs).median().T.reset_index(drop=True)
 assert m.index.equals(e.index)
 return m,e
def ind(m):
 a,b,c,d=[m.index[m.cohort.eq(k)&m.type.eq(v)].to_numpy() for k in ['A','B'] for v in ['AT8','GVD']]
 assert [len(x) for x in [a,b,c,d]]==[5,6,6,6]
 return a,b,c,d
def specs():
 m,e=read_raw()
 z=e.dropna(axis=1)
 refs=[g for g in NEURO if g in z]
 assert len(refs)>=4 and not set(refs)&set(GVD_CONTR)
 return m,{'mediana':e.sub(z.median(axis=1),axis=0),'bruto':e,'neuronal':e.sub(z[refs].mean(axis=1),axis=0)},refs
def compare():
 m,mats,rf=specs();pub=reference();rows=[];comp=[];allz=[]
 for tag,e in mats.items():
  for kind in ['AT8','GVD']:
   r=[]
   for b in ['A','B']:
    i=m.cohort.eq(b);q=e[i&m.type.eq(kind)];u=e[i&m.type.eq('control')]
    f=q.mean()-u.mean()
    r.append(f.where((q.count()>=2)&(u.count()>=2)))
   df=pd.DataFrame({'a':r[0],'b':r[1],'articulo':pub[kind]}).dropna()
   df['media']=(df.a+df.b)/2
   allz.append(df.rename_axis('gen').reset_index().assign(modelo=tag,grupo=kind))
   for j in ['a','b','media']:rows.append(dict(modelo=tag,grupo=kind,lote=j,**co(df[j],df.articulo)))
 for k,w in refs().items():
  u=pub.AT8.dropna()
  for f in ['todas','q_al_menos_una','q_dos']:
   a,b=k.split('_')
   t=weiner();t=t[t.tejido.eq(a)&t.modelo.eq(b)].set_index('gen')
   idx=u.index.intersection(w.index)
   cond1,cond2=pub.q_AT8[idx]<.05,t.q[idx]<.05
   if f!='todas':idx=idx[(cond1|cond2) if f=='q_al_menos_una' else (cond1&cond2)]
   if len(idx)>3:comp.append(dict(tejido=k,seleccion=f,**co(u[idx],w[idx])))
 save(rows,'gvd_contraste');save(pd.concat(allz),'gvd_tabla');save(comp,'gvd_cruce')
 return pd.DataFrame(rows),pd.DataFrame(comp)
def allsign():
 z=refs()
 x,y=part0()[0]['AD']
 zz=(x-y).dropna(axis=1)
 return sigsets()|z|{'hipocampo_AD':zz.mean()}
def weights(w,genes):
 idx=w.index.intersection(genes)
 a=w[idx].to_numpy(dtype=float);a=(a-a.mean())/np.linalg.norm(a-a.mean())
 return idx,a
def run():
 m,mats,rf=specs()
 print('patrones',len(m),mats['bruto'].shape,len(mats['bruto'].dropna(axis=1).columns),rf,flush=True)
 a,b,c,d=ind(m);valid=np.r_[a,b,c,d]
 ss=allsign()
 rows=[];mass0=[]
 for name,mx in mats.items():
  x=mx.loc[valid].dropna(axis=1)
  g=x.columns
  mat=mx[g]
  ctrl=np.flatnonzero(m['type']=='control')
  ar=mat.to_numpy().T
  est=mass(*(ar[:,i] for i in (a,b,c,d)))
  res=pd.DataFrame(est,index=g);res.index.name='gen'
  res['q']=bh(res.p_max);res['holm']=holm(res.p_max);res['modelo']=name
  mass0.append(res.reset_index())
  items={k:([k],mat[k].values) for k in EXTRA_HIP if k in g}
  for label,w in ss.items():
   idx,wt=weights(w,g)
   items['firma_'+label]=(idx,mat[idx].to_numpy()@wt)
  for label,(idx,f) in items.items():
   is_s=label.startswith('firma_')
   main=label in GVD_CONTR
   do=main or is_s or label in ['MAPT','SQSTM1','PURA','HSPA8','TOMM34','MLF2','PPIA','CHMP1A','HNRNPU']
   args=[f[i] for i in (a,b,c,d)]
   out=one(*args,do)
   if not is_s:
    for k in ['b_min','b_max','li','ls']:out['porc_'+k]=100*np.expm1(np.log(2.)*out[k])
   else:
    # medidas relativas de concordancia descriptiva en la media de ambas tandas
    w=ss[label[6:]][idx]
    shift=(mat.iloc[a][idx].mean()-mat.iloc[b][idx].mean()+mat.iloc[c][idx].mean()-mat.iloc[d][idx].mean())/2
    out['r']=shift.corr(w)
   rows.append(dict(modelo=name,objetivo=label,principal=main and name=='mediana',genes=len(idx),**out))
  print(name,len(res),(res.q<.05).sum(),flush=True)
 q=pd.DataFrame(rows);q['q_expl']=bh(q.p_max)
 primary=q[q.principal].copy().set_index('objetivo').reindex(GVD_CONTR).reset_index()
 primary['holm_t']=holm(primary.p_max.fillna(1.));primary['holm_signo']=holm(primary.p_signo_max.fillna(1.))
 save(primary,'gvd_principal');save(q,'gvd_robusto');save(pd.concat(mass0),'gvd_genoma')
 a,b=compare()
 print(report(primary,'objetivo genes b_min b_max p_max p_signo_max holm_t holm_signo r'))
 print(report(q[q.modelo.eq('mediana')&q.objetivo.isin(['firma_EC','firma_L5','firma_hipocampo_AD','firma_congelado_Original','firma_fijado_Original','MAPT','PURA','HNRNPU','TOMM34','HSPA8'])],'objetivo genes b_min b_max p_max p_signo_max r'))
 print(report(a[a.lote.eq('media')]))
 print(report(b[b.tejido.str.contains('Original')]))
if __name__=='__main__':run()
