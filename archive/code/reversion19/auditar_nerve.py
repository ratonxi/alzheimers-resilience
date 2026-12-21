"""Reproducir cambios, Student y ROTS de S14–15 (Hurst, 2023) desde el suplemento público.
Ejemplo: python auditar_nerve.py mmc11.xlsx --out resultados
Dependencias: numpy, pandas, scipy, python-calamine.
"""
import argparse,json,math,hashlib
from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd
from scipy import stats
from python_calamine import CalamineWorkbook as CW
SS=np.r_[np.arange(21)/100,np.arange(11,51)/50,np.arange(6,26)/5,np.inf]
TOP=np.r_[np.arange(1,21)*5,np.arange(11,51)*10,np.arange(21,36)*25]
def data0(path):
 if hashlib.sha256(path.read_bytes()).hexdigest()!='36e5117ba53aa55891c0d1addbafd2b7dc403763c038b184fe0311bcd0406c03':raise ValueError('Archivo distinto al auditado')
 book=CW.from_path(str(path))
 l=book.get_sheet_by_index(14).to_python();q=book.get_sheet_by_index(15).to_python()
 assert l[2][1]=='NRN1 treated' and l[2][4]=='Vehicle treated'
 d=pd.DataFrame(l[5:],columns=l[4]).set_index('ProteinID')
 z=pd.DataFrame(q[3:],columns=q[2]).set_index('ProteinsIDs')
 assert d.index.is_unique and z.index.is_unique and set(d.index)==set(z.index) and len(d)==8238
 z=z.loc[d.index].astype(float)
 x=d.iloc[:,:7].to_numpy(dtype=float)
 assert np.isfinite(x).all()
 u=z.rename(columns={f:t for f,t in zip(z.columns,['p_S15','b_S15','q_S15'])})
 for y,k in [('ac','UniprotID'),('exclusivos','# Unique\nPeptides'),('peptidos','# Peptides'),('numero_psm','# PSMs'),('aa','# AAs'),('peso','MW\n[kDa]')]:
  u[y]=d[k].values
 u['simbolo']=u.index.str.split('|').str[0].str.upper()
 u['anotacion']=d.Description.str.extract(r'\bGN=([^ ]+)',expand=False).str.upper()
 u['master']=d.Master.eq('IsMasterProtein')
 u['alta']=d['Protein FDR\nConfidence:\nCombined'].eq('High')
 u['enlace']=u.simbolo.str.fullmatch('[A-Z0-9._-]+')&~u.simbolo.duplicated(keep=False)
 return u,x
def r_uniform(seed):
 # Statistical RNG used by R set.seed() for reproducibility. Only for simulation.
 s=int(seed);w=[]
 for i in range(50+625):
  s=(69069*s+1)%4294967296
  if i>=51:w.append(s)
 assert len(w)==624
 rng=np.random.RandomState()
 rng.set_state(('MT19937',np.array(w,dtype=np.uint32),624,0,0.))
 while True:yield from (rng.randint(0,4294967296,16384,dtype=np.uint32).astype(float)/4294967296)
def r_int(n,g):
 # The small-sample rejection sampler in R >= 3.6. Integer n from 1 to 7.
 mask=(1<<(n-1).bit_length())-1
 while True:
  j=int(next(g)*65536)&mask
  if j<n:return j
def drawings(k=3,B=100,seed=1):
 gen=r_uniform(seed)
 boot=np.zeros((2*B,7),int);perm=boot.copy()
 for b in range(2*B):
  for j in range(7):
   boot[b,j]=r_int(k,gen) if j<k else k+r_int(7-k,gen)
 for b in range(2*B):
  v=list(range(7))
  for j in range(7):
   m=7-j;l=r_int(m,gen)
   perm[b,j]=v[l];v[l]=v[m-1]
 return boot,perm
def contrast(x,k):
 a=x[...,:k];b=x[...,k:]
 delta=a.mean(-1)-b.mean(-1)
 err=np.sqrt((a.var(-1,ddof=1)*(k-1)+b.var(-1,ddof=1)*(6-k))*(1/k+1/(7-k))/5)
 return delta,err
def split7(k):
 order=[]
 for s in combinations(range(7),k):
  ids=list(s)+[i for i in range(7) if i not in s]
  order.append(ids)
 return np.array(order)
def stat0(delta,se,s):
 if np.isinf(s):return abs(delta)
 with np.errstate(divide='ignore',invalid='ignore'):return np.abs(delta/(s+se))
def overlap(t,ks=TOP):
 # Rank overlap between two blocks. Resolve ties at first cut by second score.
 m=t.shape[0]//2
 assert t.shape[0]==m*2
 t0=t[:m];t1=t[m:]
 ix=np.argpartition(-t0,ks[-1]-1,axis=1)[:,:ks[-1]]
 first=np.take_along_axis(t0,ix,axis=1);second=np.take_along_axis(t1,ix,axis=1)
 ix2=np.lexsort((-second,-first),axis=1)
 v=np.take_along_axis(second,ix2,axis=1)
 cuts=np.partition(-t1,ks-1,axis=1)[:,ks-1]
 return np.stack([(v[:,:k]>=-cuts[:,i,None]).mean(1) for i,k in enumerate(ks)],axis=1)
def samples(x,o,k):
 z=[contrast(x[:,q],k) for q in o]
 return tuple(np.stack(a) for a in zip(*z))
def optimum(x,k,B=100,seed=1):
 boot,rep=drawings(k,B,seed)
 d,s=samples(x,boot,k);p,q=samples(x,rep,k)
 details=[]
 for a in SS:
  b=overlap(stat0(d,s,a))
  r=overlap(stat0(p,q,a))
  with np.errstate(divide='ignore',invalid='ignore'):z=(b.mean(0)-r.mean(0))/b.std(0,ddof=1)
  for t,v,h,w in zip(TOP,z,b.mean(0),r.mean(0)):
   if np.isfinite(v):details.append(dict(a=a,k=int(t),z=float(v),R=float(h),null=float(w)))
 return pd.DataFrame(details).sort_values('z',ascending=False)
def freq(order,k):
 choices=[tuple(s) for s in combinations(range(7),k)]
 idx=[choices.index(tuple(sorted(r[:k]))) for r in order]
 return np.bincount(idx,minlength=len(choices))
def fdr(x,k,a,frequency=None,ret=False):
 D,S=samples(x,split7(k),k)
 v=stat0(D,S,a)
 assert v.shape==(35,len(x))
 obs=v[0];ids=np.argsort(-obs)
 z=obs[ids]
 assert (np.diff(z)<0).all()
 cnt=np.stack([np.searchsorted(np.sort(-u),-z,side='right') for u in v])
 assert (cnt[0]==np.arange(1,len(x)+1)).all()
 if frequency is not None:mat=np.repeat(cnt,frequency,axis=0)
 else:mat=cnt
 N=np.median(mat,axis=0)
 val=N/np.arange(1,len(obs)+1)
 adjusted=np.minimum(1,np.minimum.accumulate(val[::-1])[::-1])
 if ret:return dict(orden=ids,rango=np.argsort(ids)+1,n=N,valor=val,q=adjusted[np.argsort(ids)],cuenta=cnt,est=obs)
 return adjusted[np.argsort(ids)]
def empirical(x,ref):
 d,se=contrast(x,3)
 vals=[]
 for s in SS:
  order=np.argsort(-stat0(d,se,s))
  vals.append(dict(a=s,inversiones=int(sum(np.diff(ref[order])<0)),coinciden216=int(sum(ref[order[:216]]<.102))))
 a=pd.DataFrame(vals)
 assert (a.inversiones==0).sum()==1
 return a.loc[a.inversiones.idxmin(),'a'],a
def check_r():
 g=r_uniform(1)
 assert np.allclose([next(g) for i in range(5)],[.2655086631421,.3721238996368,.5728533633519,.9082077899948,.2016819310375],rtol=0,atol=5.e-10)

def core(path):
 u,x=data0(path);delta,se=contrast(x,3)
 e=stats.ttest_ind(x[:,:3],x[:,3:],axis=1,equal_var=True)
 assert np.allclose(delta,u.b_S15,rtol=0,atol=5.e-8)
 assert np.allclose(e.pvalue,u.p_S15,rtol=0,atol=5.1e-10)
 u['b']=delta;u['p']=e.pvalue;u['ee']=se;u['promedio']=x.mean(axis=1)
 u['qBH']=stats.false_discovery_control(e.pvalue)
 u['student']=u.p<.05
 u['literal']=u.q_S15<.1
 u['grupo216']=u.q_S15<=.101851853
 u['ambos']=u.grupo216&u.student
 u['estable']=(np.stack([(np.mean(np.delete(x,j,1)[:,:3-int(j<3)],axis=1)-np.mean(np.delete(x,j,1)[:,3-int(j<3):],axis=1))*delta for j in range(7)],1)>0).all(1)
 return u,x
def exact_t(x):
 d,s=samples(x,split7(3),3)
 v=abs(d)/s
 p=(v>=v[0]-1.e-10).mean(0)
 mx=(v.max(1)[:,None]>=v[0]-1.e-10).mean(0)
 assert p.min()>=1/35 and np.all(p<=mx)
 return p,mx
def analysis(path,dest,optim=True):
 check_r()
 dest.mkdir(parents=True,exist_ok=True)
 u,x=core(path)
 a,z=empirical(x,u.q_S15.to_numpy())
 assert a==.08
 recurrence=freq(drawings()[1],3)
 q=fdr(x,3,a,recurrence,True)
 whole=fdr(x,3,a,None,True)
 assert np.allclose(u.q_S15,q['q'],rtol=0,atol=5.1e-10)
 assert np.isclose(q['valor'][215],22/216) and q['n'][215]==22
 assert np.isclose(whole['valor'][215],22/216)
 u['rango_ROTS']=q['rango'];u['d_ROTS']=q['est'];u['q_ROTS']=q['q'];u['q_35']=whole['q']
 u['p_35'],u['max_35']=exact_t(x)
 u['pertenece216']=u.rango_ROTS<=216
 assert u.pertenece216.equals(u.grupo216)
 qerr=abs(u.q_ROTS-u.q_S15).max()
 low=u[u.literal].index.tolist()
 out=dict(proteinas=len(u),error_cambio=float(abs(u.b-u.b_S15).max()),error_p=float(abs(u.p-u.p_S15).max()),error_ROTS=float(qerr),
    n_student=int(u.student.sum()),mas=int(sum(u.student&(u.b>0))),menos=int(sum(u.student&(u.b<0))),
    estricto=int(u.literal.sum()),por_debajo=low,segundo=float(u.q_S15.nsmallest(2).max()),
    empatadas=int(u.grupo216.sum()-u.literal.sum()),en_ambos=int(u.ambos.sum()),seleccion_35=int(sum(u.q_35<.1)),
    nominal_BH_10=int(sum(u.qBH<.1)),p_exacta_menor=float(u.p_35.min()),minimo_max=float(u.max_35.min()),
    n_estables=int(u.estable.sum()),simbolo_unico=int(u.enlace.sum()),n_alta=int(u.alta.sum()),n_exclusivo=int(u.exclusivos.gt(0).sum()),
    constante=float(a),numerador=int(q['n'][215]),cociente=float(q['valor'][215]))
 if optim:
  t=optimum(x,3)
  opt=t.iloc[0];out.update(a1=float(opt.a),K=int(opt.k),z=float(opt.z),R=float(opt.R))
  assert np.isclose(opt.a,a)
  t.to_csv(dest/'nrn_ajustes.tsv',sep='\t',index=False,float_format='%.12g')
 z.to_csv(dest/'nrn_orden.tsv',sep='\t',index=False,float_format='%.12g')
 u.rename_axis('proteina').reset_index().to_csv(dest/'nrn_respuesta.tsv',sep='\t',index=False,float_format='%.13g')
 (dest/'nrn_auditoria.json').write_text(json.dumps(out,ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf8')
 return out
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('fichero',type=Path);arg.add_argument('--out',type=Path,default=Path('resultados'))
 opt=arg.parse_args();print(json.dumps(analysis(opt.fichero,opt.out),indent=2))
