"""Control reproducible de S4–6, S9–11 y S14–16 de Smukowski et al., 2024.
Requiere numpy, scipy y openpyxl. Lee copias locales o recupera las tablas públicas sin datos individuales.
python auditar_arn.py datos --source plos --out comprobacion
"""
import argparse, csv, hashlib, io, json, math, urllib.request
from pathlib import Path
import numpy as np
from openpyxl import load_workbook
from scipy import stats,special
SPEC={6:('frontal',11,0,1195),11:('temporal',7,1,573),16:('raton',7,1,548)}
SHA={4:'d312378673ee3cf16609688fad52f46d8f976b9daa2bdeb359203fd9f1e6ed35',
5:'50fbdfa018740e6b43364473fae5932356ceb0312949fb4bb8dc5622667788af',
6:'c931e031c62fbbe69f1157e97e513bd74fc31516e3c6d01ee7a4ef4854abca5e',
9:'e0f79b949d0f7a5b87b4ab2d059b0c33707c854124f7e69938b4346d65552025',
10:'bfb43c88186b9d68dcaffa43bbdf3b97c935f35390b1e9af52eefd12c7e2fe14',
11:'757161ab47bfd11835e1c10e009f5eafe8eec3d5cb20b0080b38aa871ec83468',
14:'b3aa837a2e2aaa27f949f66c544690a6e53c57b9e1f92ffb567f9af07c629ba5',
15:'af2fc55084eb2d7e46bee3328afbae65303811a93d85f117d0fdf6ac45068032',
16:'b404b1bbc769c2f352e0e0d510bb8f8712a84ef6709cf76b985a973e54646111'}
def source(k,path,src):
 name=f'pgen.1011359.s{k+17:03d}.xlsx'
 urls={'plos':'https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/journal.'+name[:-5],
       'pmc':'https://pmc-oa-opendata.s3.amazonaws.com/PMC11309398.1/'+name}
 base=path/name
 if not base.exists():
  local=[q for q in (path/('PMC11309398__'+name),path/('PLOS__'+name)) if q.exists()]
  if local:base=local[0]
 if base.exists():data=base.read_bytes()
 else:
  if src=='local':raise FileNotFoundError(name)
  with urllib.request.urlopen(urls[src],timeout=55) as r:data=r.read(8_000_000)
 if hashlib.sha256(data).hexdigest()!=SHA[k]:raise ValueError('No corresponde a la versión examinada de S'+str(k))
 if not base.exists():path.mkdir(parents=True,exist_ok=True);base.write_bytes(data)
 w=load_workbook(io.BytesIO(data),read_only=True,data_only=True)
 try:
  rows=[r for r in w.worksheets[0].values if r[0] is not None]
 finally:w.close()
 assert len(set(q[0] for q in rows))==len(rows)
 return rows
def write(rows,dest):
 with Path(dest).open('w',encoding='utf8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
  w.writeheader();w.writerows(rows)
def alg(h,s,u,v,c):
 return s/(v+c)-h/(u+c)
def count(x):return int(np.count_nonzero(x))
def exact(k,read):
 tag,df,c,m=SPEC[k]
 hdr,*rows=read(k);assert len(rows)==m
 assert list(hdr[3:9])==['HomLog2FC','SynLog2FC','HomSE','SynSE','Log2FC','pval']
 keys=[q[0] for q in rows];symbol=[q[1] for q in rows]
 h,s,u,v,d,p=np.array([q[3:9] for q in rows],float).T
 assert np.max(abs(s-h-d))<2.e-12 and min(u.min(),v.min())>0 and p.min()>0 and p.max()<1
 z=alg(h,s,u,v,c)
 # Fit a single scale from the medians (no assumption about the matching of rows).
 q=np.argsort(np.abs(z))[::-1];r=np.argsort(p)
 scale=stats.t.isf(p[r[m//2]]/2,df)/abs(z[q[m//2]])
 val=2*stats.t.sf(np.abs(z)*scale,df)
 also=special.betainc(df/2,.5,df/(df+(z*scale)**2))
 assert np.max(abs(val/also-1))<2.e-10
 err=abs(val[q]/p[r]-1)
 assert np.max(err)<2.e-9
 assert np.min(np.diff(np.sort(p))/np.sort(p)[:-1])>5.e-9
 # Match in both directions. No gene name, parameter tuning per gene, or lookup by group.
 ord0=np.empty(m,int);ord0[r]=np.arange(m)
 ord1=np.empty(m,int);ord1[q]=np.arange(m)
 orig=r[ord1];dest=q[ord0]
 assert np.array_equal(dest[orig],np.arange(m))
 assert np.array_equal(np.argsort(val),q)
 assert np.max(abs(val/p[orig]-1))<2.e-9
 overlap={}
 for j,ff,ee in [(k-2,h,u),(k-1,s,v)]:
  a={x[0]:x[1:] for x in read(j)[1:]}
  idx=[i for i,name in enumerate(keys) if name in a]
  assert idx
  err_fc=max(abs(a[keys[i]][2]-ff[i]) for i in idx)
  err_pp=max(abs(a[keys[i]][3]-math.erfc(abs(ff[i]/ee[i])/math.sqrt(2))) for i in idx)
  assert err_fc<1.e-10 and err_pp<1.e-10
  overlap['S'+str(j)]=dict(coincidencias=len(idx),error_fc=err_fc,error_p=err_pp)
 worst=abs(d)/(u+v)
 best=abs(d)/np.maximum(abs(u-v),np.finfo(float).tiny)
 pw,pb=2*stats.norm.sf(worst),2*stats.norm.sf(best)
 rho=(u*u+v*v-(d/stats.norm.isf(.025))**2)/(2*u*v)
 assert np.array_equal(rho>1,pb>.05) and np.array_equal(rho<=-1,pw<=.05)
 p0=2*stats.norm.sf(abs(d)/np.hypot(u,v))
 aout=dict(panel=tag,n=m,positivas=count(d>0),c=c,gl=df,escala=float(scale),suma_error_fc_max=float(abs(s-h-d).max()),
  max_error_rel_orden=float(err.max()),filas_coincidentes=count(orig==np.arange(m)),mismo_signo=count(z*d>0),
  contraste_con_Wald=overlap,indicadores_rangos={str(top):len(set(q[:top])&set(r[:top])) for top in [5,10,20,50,100]},
  rho_spearman_orden=float(stats.spearmanr(p,val).statistic),
  filas_que_conservan_nominal_en_toda_rho=count(pw<=.05),filas_que_no_alcanzan_nominal_en_ninguna_rho=count(pb>.05),
  filas_que_conservan_Bonferroni_30k=count(pw<.05/30000),filas_que_conservan_Bonferroni_60k=count(pw<.05/60000),
  filas_con_p_reconstruida_menor_que_p_mejor=count(val<pb),nominal_si_rho_cero=count(p0<=.05))
 grid=[];out=[]
 for r0 in [-1,0,.25,.5,.75,.9,.95,1]:
  se=np.sqrt((u-v)**2+2*u*v*(1-r0))
  zz=abs(d)/np.maximum(se,np.finfo(float).tiny)
  pp=2*stats.norm.sf(zz);pt=2*stats.t.sf(zz,df)
  grid.append(dict(tabla=k,panel=tag,rho=r0,n=m,normal05=count(pp<.05),normal30k=count(pp<.05/30000),
    normal60k=count(pp<.05/60000),t05=count(pt<.05),t30k=count(pt<.05/30000),t60k=count(pt<.05/60000)))
 for i,key in enumerate(keys):
  out.append(dict(tabla=k,panel=tag,fila=i+2,ensembl=key,gen=symbol[i],hom=h[i],sin=s[i],se_h=u[i],se_s=v[i],delta=d[i],
    z=z[i],p_fila=p[i],p_modelo=val[i],rango_fila=ord0[i]+1,rango_modelo=ord1[i]+1,fila_de_p_modelo=orig[i]+2,
    gen_cuyo_valor_esta_aqui=symbol[dest[i]],se_min=abs(u[i]-v[i]),se_max=u[i]+v[i],rho_min_05=rho[i],
    p_mejor=pb[i],p_rho0=p0[i],p_peor=pw[i],p_t_peor=2*stats.t.sf(worst[i],df)))
 return aout,out,grid
def run(path,folder,src='local'):
 folder.mkdir(exist_ok=True,parents=True)
 rows=[];grid=[];result={}
 for k in SPEC:
  aout,xx,tt=exact(k,lambda j:source(j,path,src))
  result['S'+str(k)]=aout
  rows+=xx;grid+=tt
 by_id=lambda k:{x['ensembl'].split('.')[0]:x for x in rows if x['tabla']==k}
 a,b=by_id(6),by_id(11)
 assert len(a)==SPEC[6][-1] and len(b)==SPEC[11][-1]
 shared=[]
 for key in sorted(set(a)&set(b)):
  h,t=a[key],b[key];agree=h['delta']*t['delta']>0
  y=dict(ensembl=key,gen=h['gen'],frontal=h['delta'],temporal=t['delta'],mismo_signo=int(agree))
  for col in ['p_mejor','p_rho0','p_peor','p_t_peor']:
   y[col]=max(h[col],t[col]) if agree else 1.
  shared.append(y)
 result['dos_areas']=dict(comunes=len(shared),mismo_signo=sum(v['mismo_signo'] for v in shared),
   conjuncion_nominal_normal={k:sum(int(v[k]<.05) for v in shared) for k in ['p_mejor','p_rho0','p_peor']})
 write(rows,folder/'arn_filas.tsv')
 write(grid,folder/'arn_rho.tsv')
 write(shared,folder/'arn_dos.tsv')
 (folder/'arn_auditoria.json').write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf8')
 return result
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__)
 arg.add_argument('directorio',type=Path)
 arg.add_argument('--source',choices=['plos','pmc','local'],default='local')
 arg.add_argument('--out',type=Path,default=Path('resultados'))
 opt=arg.parse_args();print(json.dumps(run(opt.directorio,opt.out,opt.source),ensure_ascii=False,indent=2))
