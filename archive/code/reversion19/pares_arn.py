"""Estudio cuantitativo de GSE237258. Solo se escriben resúmenes por gen.
python pares_arn.py directorio_de_origen --out resultados
Requiere numpy, scipy, pandas y openpyxl. Obtención y huellas en fuentes_arn.tsv.
"""
import argparse, csv, gzip, hashlib, io, json, math, re, tarfile
import numpy as np,pandas as pd
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from scipy import stats
from openpyxl import load_workbook
MOUSE={'wgEncodeGencodeAttrsVM29.txt.gz':'50ad5e9a2d8196cca6f031d36d91efbb185aad6d5ae864e2b74bb8bdc752810f',
 'GSE237258_RAW.tar':'03ef4188755b363123efcf01d7b73b6acf1ebd636614b4f7c1d443baf4c3da49',
 'GSE237258_series_matrix.txt.gz':'7d7b0a0b048fb50d1718f1438677197ae99927e4580c80a848027190c89b90d3',
 'gencode.vM31.primary_assembly.annotation.gtf.gz':'281fd477257265f53a7aa8a1283c13450479d2f83997648cc078b5aee4d61b61',
 'pgen.1011359.s018.xlsx':'c898a41c844c531f4cd4a0c98fc658cd49f65e010ec42f8c953a5cb68966110c'}
def checked(base,k,files=MOUSE):
 path=base/k
 if not path.exists() and k.startswith('pgen.'):path=base/('PMC11309398__'+k)
 if hashlib.sha256(path.read_bytes()).hexdigest()!=files[k]:raise ValueError('Archivo incompatible '+k)
 return path
def annot(file,what='transcript'):
 pat=re.compile(r'(gene_id|transcript_id|gene_type|gene_name) "([^"]+)"')
 out=[]
 with gzip.open(file,'rt',encoding='utf8') as f:
  for row in f:
   if f'\t{what}\t' not in row:continue
   fields=row.split('\t',8)
   if fields[2]!=what:continue
   d=dict(pat.findall(fields[8]))
   out.append([d.get('transcript_id',''),d['gene_id'],d.get('gene_name',''),d.get('gene_type','')])
 return pd.DataFrame(out,columns=['tx','ensembl','gen','tipo'])
def meta(file):
 with gzip.open(file,'rt',encoding='utf-8-sig',errors='strict') as f:
  fields=[x for x in csv.reader(f,delimiter='\t') if x and x[0].startswith('!Sample_')]
 def get(k):
  q=[x[1:] for x in fields if x[0]=='!Sample_'+k]
  assert len(q)==1
  return q[0]
 heads=get('geo_accession')
 p=pd.DataFrame(index=heads)
 for x in fields:
  if x[0]!='!Sample_characteristics_ch1':continue
  name=x[1].split(':')[0]
  assert all(q.startswith(name+': ') for q in x[1:])
  p[name]=[q.split(': ',1)[1] for q in x[1:]]
 w=load_workbook(checked(file.parent,'pgen.1011359.s018.xlsx'),read_only=True,data_only=True)
 try:rows=list(w.worksheets[0].values)
 finally:w.close()
 i=next(i for i,r in enumerate(rows) if r[0]=='Mouse Frontal Lobe')
 m=[list(x[:4]) for x in rows[i+2:i+16]]
 assert len(m)==14 and len(set(a for a,_,_,_ in m))==14
 ss={str(a).removeprefix('WT'):(c=='AD',s=='Female') for a,c,_,s in m}
 assert len(ss)==14 and len(p)==28
 return p,ss
def extract(base,k=31):
 if k==31:ann=annot(checked(base,'gencode.vM31.primary_assembly.annotation.gtf.gz')).set_index('tx')
 elif k==29:
  with gzip.open(checked(base,'wgEncodeGencodeAttrsVM29.txt.gz'),'rt',encoding='utf-8') as file:
   rows=[r.split('\t',5)[:5] for r in file]
  ann=pd.DataFrame(rows,columns=['ensembl','gen','tipo','omit','tx']).set_index('tx').drop(columns='omit')
 else:raise ValueError(k)
 assert ann.index.is_unique
 p,ss=meta(checked(base,'GSE237258_series_matrix.txt.gz'))
 samples=[];n=[];t=[];lengths=[];ids=[];wave=None
 with tarfile.open(checked(base,'GSE237258_RAW.tar')) as f:
  files=[x for x in f.getmembers() if x.isfile()]
  assert len(files)==28
  for x in sorted(files,key=lambda x:x.name):
   m=re.fullmatch(r'(GSM\d+)_([0-9A-Za-z]+)_(WT|APP)_(Hom|Syn)\.sf\.gz',x.name)
   assert m and x.size<6.e6
   access,animal,gp,fr=m.groups()
   assert (gp=='APP')==ss[animal][0]
   assert (fr=='Hom')==(p.loc[access,'cell type']=='Bulk brain homogenate')
   assert (gp=='APP')==(p.loc[access,'genotype']=='APP/PSEN1')
   ids.append(access);samples.append((animal,fr))
   with gzip.open(f.extractfile(x)) as g:r=pd.read_csv(g,sep='\t',index_col='Name')
   assert r.index.is_unique and r.TPM.min()>=0 and r.NumReads.min()>=0 and abs(r.TPM.sum()-1.e6)<.2
   if wave is None:wave=r.index
   else:
    assert not len(wave.difference(r.index)) and len(wave)==len(r.index)
    r=r.reindex(wave)
   n.append(r.NumReads.values)
   t.append(r.TPM.values)
   lengths.append(r.EffectiveLength.values)
 assert set(ids)==set(p.index)
 assert set(samples)=={(s,f) for s in ss for f in ['Hom','Syn']}
 order=sorted(ss);names=pd.MultiIndex.from_product([order,['Hom','Syn']])
 case,fem=np.asarray([ss[s] for s in order]).T
 assert case.sum()==8 and fem.sum()==5
 use=wave.isin(ann.index)
 ti=ann.loc[wave[use]]
 lookup=ti.drop_duplicates('ensembl').set_index('ensembl')
 h=ti.groupby('ensembl').size()
 print('transcritos, mapeados, genes',len(wave),use.sum(),len(h),flush=True)
 ws={}
 def genes(a):
  vals=np.asarray(a).T
  res=pd.DataFrame(vals[use],columns=pd.MultiIndex.from_tuples(samples)).groupby(ti.ensembl.values).sum().reindex(columns=names)
  assert np.allclose(vals[use].sum(0),res.loc[:,samples].sum(0))
  return res
 counts=genes(n);tpm=genes(t)
 wt=genes(np.asarray(t)*np.asarray(lengths))
 lost=(np.asarray(t)[:,~use].sum(axis=1)/1.e6)
 ws.update(transcritos=int(len(wave)),coinciden=int(use.sum()),genes=len(counts),faltante_max=float(lost.max()),
  lecturas_min=int(np.rint(counts.sum().min())),lecturas_max=int(np.rint(counts.sum().max())),n_fem_caso=int((case&fem).sum()),n_fem_ctrl=int((~case&fem).sum()))
 assert lost.max()<.01,ws
 assert counts.index.equals(tpm.index) and tpm.index.equals(wt.index)
 out=lookup.loc[counts.index].copy()
 out['transcritos']=h
 out['tx_annot']=ann.groupby('ensembl').size()
 out['completo']=out.transcritos==out.tx_annot
 return out,counts,tpm,wt,case,fem,ws
def write(rows,dest):
 u=pd.DataFrame(rows)
 assert u.columns.is_unique
 u.to_csv(dest,sep='\t',index=False,lineterminator='\n',float_format='%.13g')
def cache(src,temp,k=31):
 z,n,t,w,c,f,h=extract(src,k)
 temp=Path(temp);temp.mkdir(parents=True,exist_ok=True)
 np.savez_compressed(temp/'geo237.npz',n=n.values,t=t.values,w=w.values,c=c,f=f,log=np.array(json.dumps(h)))
 write(z.reset_index(),temp/'geo237.tsv')
def recover(tmp):
 data=np.load(Path(tmp)/'geo237.npz',allow_pickle=False)
 a=pd.read_csv(Path(tmp)/'geo237.tsv',sep='\t',keep_default_na=False).set_index('ensembl')
 return a,*(data[k].copy() for k in ['n','t','w','c','f']),json.loads(data['log'].item())

def mask0(x,mask):
 # x = genes * observations
 a=x[:,mask];b=x[:,~mask]
 r=stats.ttest_ind(a,b,axis=1,equal_var=False)
 m=a.mean(1);n=b.mean(1)
 d=m-n;ss=a.var(1,ddof=1)/a.shape[1]+b.var(1,ddof=1)/b.shape[1]
 conf=stats.t.ppf(.975,r.df)*np.sqrt(ss)
 denom=np.sqrt(ss)
 p=np.where(np.isfinite(r.pvalue),r.pvalue,1)
 pbh=stats.false_discovery_control(p)
 left=(a.sum(1,keepdims=True)-a)/(a.shape[1]-1)-n[:,None]
 right=m[:,None]-(b.sum(1,keepdims=True)-b)/(b.shape[1]-1)
 return pd.DataFrame(dict(b=d,se=denom,li=d-conf,ls=d+conf,med=np.median(a,1)-np.median(b,1),p=p,q=pbh,df=r.df,
    t=r.statistic,omitir_min=np.minimum(left.min(1),right.min(1)),omitir_max=np.maximum(left.max(1),right.max(1))))
@lru_cache(None)
def all_masks(n,k):
 sets=np.array(list(combinations(range(n),k)))
 z=np.zeros((len(sets),n));z[np.arange(len(sets))[:,None],sets]=1
 return z
def all_t(x,z):
 n=x.shape[1];k=z[0].sum()
 t=n-k
 # remove row offset first
 y=x-x.mean(1)[:,None]
 ss=y*y
 a=z@y.T;d=a*(n/(k*t))
 b=z@ss.T;c=ss.sum(1)-b
 se2=(b-a*a/k)/(k*(k-1))+(c-a*a/t)/(t*(t-1))
 tol=np.finfo(float).eps*10*np.sum(ss,1)
 assert np.all(se2>=-tol)
 small=se2<=tol*1.e-3
 with np.errstate(divide='ignore',invalid='ignore'):
  val=abs(d)/np.sqrt(se2)
  val=np.where(small,np.where(abs(d)>np.sqrt(tol),np.inf,0),val)
 assert not np.isnan(val).any()
 return val
def perm(x,mask,control=True,stratum=None):
 n=x.shape[1];k=int(mask.sum())
 z=all_masks(n,k)
 if stratum is not None:z=z[(z@stratum)==(mask@np.asarray(stratum,float))]
 pos=np.flatnonzero((z==mask[None,:]).all(1))
 assert len(pos)==1
 cmax=np.zeros(len(z));norm=[];ps=[]
 for off in range(0,len(x),416):
  d=x[off:off+416]
  a=all_t(d,z);v=a[pos[0]]
  if control:
   chk=stats.ttest_ind(d[:,mask],d[:,~mask],axis=1,equal_var=False)
   assert np.allclose(v,np.nan_to_num(abs(chk.statistic),posinf=np.inf),atol=2.e-8,rtol=2.e-7)
  norm.append(v)
  ps.append((a>=v*(1-2.e-11)-2.e-12).mean(0))
  cmax=np.maximum(cmax,a.max(1))
 v=np.concatenate(norm);p=np.concatenate(ps)
 sortedm=np.sort(cmax)
 pmax=(len(z)-np.searchsorted(sortedm,v*(1-2.e-11)-2.e-12,side='left'))/len(z)
 assert p.min()>=1/len(z) and np.all(pmax>=p)
 return pd.DataFrame({'perm':p,'q_perm':stats.false_discovery_control(p),'p_max':pmax,'asignaciones':len(z)})
def test_est():
 rng=np.random.default_rng(42)
 for n,k in [(6,3),(9,4),(14,8),(14,6)]:
  u=rng.normal(size=(11,n))*rng.random((11,1))*10+rng.random((11,1))*10
  z=all_masks(n,k)
  assert len(z)==math.comb(n,k)
  c=all_t(u,z)
  check=z.astype(bool)
  pos=np.stack([u[:,j] for j in check]);neg=np.stack([u[:,~j] for j in check])
  assert np.allclose(c,abs(stats.ttest_ind(pos,neg,axis=2,equal_var=False).statistic))
  ref=perm(u,check[11])
  assert np.allclose(ref.perm,np.mean(c+1.e-10>=c[11],axis=0))
  assert np.allclose(ref.p_max,np.mean(c.max(axis=1,keepdims=True)+1.e-10>=c[11],axis=0))
  idx=rng.permutation(n)
  assert np.allclose(ref.values,perm(u[:,idx],check[11][idx]).values)
def fitadj(x,g,sex):
 n=x.shape[1];z=np.stack([np.ones(n),g,sex],1)
 w=np.linalg.pinv(z);b=x@w.T
 h=np.diag(z@w);e=(x-b@z.T)/(1-h)
 v=e*w[1];sd=np.sqrt(np.sum(v*v,axis=1))
 p=2*stats.t.sf(abs(b[:,1])/sd,n-3)
 return pd.DataFrame(dict(b_sexo=b[:,1],p_sexo=p,q_sexo=stats.false_discovery_control(p)))
def lc(t,eps):return np.log2(t+eps)
def median_norm(t,use):
 y=lc(t,.5)
 w=y[use]
 norm=y.copy()
 for sl in [slice(0,None,2),slice(1,None,2)]:
  z=w[:,sl]
  norm[:,sl]-=np.median(z-z.mean(axis=1,keepdims=True),axis=0)
 return norm
def ratio(y):return y[:,1::2]-y[:,0::2]
def length_norm(n,t,w):
 # Robust count scale adjusted for transcript length in each sample.
 e=w.sum(1)/np.maximum(t.sum(1),1.e-12)
 den=np.where(t>0,w/np.maximum(t,1.e-12),e[:,None])
 rate=n/np.maximum(den,1.e-6)
 ok=((rate>0).all(1))&(rate.min(1)>0)
 assert ok.sum()>1000
 a=np.log(rate[ok]);q=np.exp(np.median(a-a.mean(1,keepdims=True),axis=0))
 count=rate*np.maximum(e[:,None],1.e-6)/q
 return lc(count,.5)

def run(data,dest,label='arn'):
 a,n,t,w,c,f,h=data
 assert n.shape==(len(a),28)
 assert a.index.is_unique and list(a.columns)==['gen','tipo','transcritos','tx_annot','completo']
 # The pair differences remain on a log2 scale.
 ns=np.minimum((n[:,::2]>=10).sum(1),(n[:,1::2]>=10).sum(1))
 keep=(n>=10).sum(1)>=9;main=keep&(ns>=3)
 common=keep&(ns>=7)
 y=lc(t,.5)
 x=ratio(y)
 all0=a.loc[keep].reset_index()
 all0['tambien_principal']=main[keep]
 all0['tambien_siete']=common[keep]
 summary=[]
 for use,key in [(main,'principal'),(keep,'nueve'),(common,'siete')]:
  print(label,key,use.sum(),flush=True)
  v=pd.concat([a.loc[use].reset_index(),mask0(x[use],c),perm(x[use],c)],axis=1)
  if key=='principal':
   z=pd.concat([v,fitadj(x[use],c,f),perm(x[use],c,stratum=f).add_prefix('sexo_')],axis=1)
   for i,j in [('hom',0),('sin',1)]:
    kk=mask0(y[use,j::2],c)
    z[i]=kk.b;z['p_'+i]=kk.p
    z['medianaTPM_'+i]=np.median(t[use,j::2],1)
   z['rho_AD']=[np.corrcoef(u,v)[0,1] if min(u.std(),v.std())>1.e-9 else np.nan for u,v in zip(y[use,::2][:,c],y[use,1::2][:,c])]
   z['rho_WT']=[np.corrcoef(u,v)[0,1] if min(u.std(),v.std())>1.e-9 else np.nan for u,v in zip(y[use,::2][:,~c],y[use,1::2][:,~c])]
   assert np.allclose(z.b,z.sin-z.hom)
   for vname,v1 in [('decima',lc(t,.1)),('uno',lc(t,1.)),('med_norm',median_norm(t,main)),('longitud',length_norm(n,t,w))]:
    v0=mask0(ratio(v1)[use],c)
    for tag in ['b','p','q']:z[tag+'_'+vname]=v0[tag]
   z['estable']=((z[['b_decima','b_uno','b_med_norm','b_longitud','b_sexo','med','omitir_min','omitir_max']].mul(z.b,axis=0)>0).all(axis=1))
   write(z,dest/(label+'_raton.tsv'))
   h.update(asignaciones=int(z.asignaciones.iloc[0]),estratos=int(z.sexo_asignaciones.iloc[0]),principal=len(z),complete=int(z.completo.sum()))
  summary.append(dict(filtro=key,n=len(v),unicos=int(v.completo.sum()),p05=int((v.p<.05).sum()),bh=int((v.q<.05).sum()),min_q=v.q.min(),
     perm05=int((v.perm<.05).sum()),perm_fdr=int((v.q_perm<.05).sum()),min_qp=v.q_perm.min(),perm_maxT=int((v.p_max<.05).sum()),min_pmax=v.p_max.min()))
  if key!='principal':
   all0=all0.merge(v[['ensembl','q','p','b','perm','p_max','q_perm']].set_index('ensembl').add_suffix('_'+key),left_on='ensembl',right_index=True,how='left',validate='one_to_one')
 write(summary,dest/(label+'_raton_resumen.tsv'))
 write(all0,dest/(label+'_raton_filtros.tsv'))
 (dest/(label+'_raton.json')).write_text(json.dumps(h,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
 print(summary,flush=True)
 return z
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('directorio',type=Path);arg.add_argument('--out',type=Path,default=Path('resultados'))
 opt=arg.parse_args();opt.out.mkdir(exist_ok=True,parents=True)
 test_est();a,b,t,w,c,f,h=extract(opt.directorio)
 run((a,b.values,t.values,w.values,c,f,h),opt.out)
 a,b,t,w,c,f,h=extract(opt.directorio,29)
 run((a,b.values,t.values,w.values,c,f,h),opt.out,'arn29')
