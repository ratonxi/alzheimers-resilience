"""Reproducir tres comprobaciones humanas desde dos suplementos públicos.

Python >= 3.10, numpy, scipy y python-calamine. No usa el proyecto local.
La entrada grande tiene 228 MB. Se leen las hojas 2 y 19 por separado.
"""
from pathlib import Path
import argparse,hashlib,itertools,math,sys,csv,urllib.request,gc,re
import numpy as np
from scipy import stats
from python_calamine import CalamineWorkbook
PUBLIC=[
 ('PMC9264367.1','cn2c00222_si_004.xlsx',3579590,'26f0212315620752a0233115e6e7961b74fe98759e7d3a3e4402adc947b4930e'),
 ('PMC8825285.1','41593_2021_999_MOESM3_ESM.xlsx',227620855,'18d1328f7a8656f08b7c8df15a73fa1c2b560c215e9694d8f2839c38684745cb')]
A={'VGF':['O15240'],'SCG2':['P13521'],'SCG3':['Q8WXD2'],'SYT1':['P21579','J3KQA0'],'STXBP1':['P61764','P61764-2'],'SNAP25':['P60880','P60880-2'],'SYP':['P08247'],'SYN1':['P17600'],'RPH3A':['Q9Y2J0'],'RAB3A':['P20336']}
COV=['A0A0A0MRG2','Q13509 P09936 P07196 P12036 P09104 P46821','P14136 P55087 O75891 P43004 P43003 P15104 P17302 P09972','P02686 P09543 P60201 P20916 Q16653','P02747 P02746','P02462 P62736','P17600 P21579 P61764 P08247 Q7L0J3 P60880']
G=['VGF','SCG2','SCG3'];V=['SYP','SYN1','SYT1','SNAP25','STXBP1']
def means(q,g):return np.stack([q[j]for j in g]).mean(axis=0)
def design(x):
 out=dict(x)
 out['VGF_SCG']=x['VGF']-means(x,G[1:])
 out['VGF_SCG2']=x['VGF']-x['SCG2']
 out['gr_ves']=means(x,G)-means(x,V)
 out['quita_VGF']=means(x,G[1:])-means(x,V)
 if 'RPH3A' in x:out['RPH3A_pre']=x['RPH3A']-means(x,['SYP','RAB3A','SYT1','STXBP1','SNAP25'])
 assert np.allclose(out['gr_ves'],out['quita_VGF']+out['VGF_SCG']/3.,equal_nan=True)
 return out
def fetch(item,args):
 folder,fn,size,want=item
 def check(p):
  assert p.stat().st_size==size,f'Tamaño no válido {fn}'
  h=hashlib.sha256()
  with p.open('rb') as f:
   for part in iter(lambda:f.read(1048576),b''):h.update(part)
  assert h.hexdigest()==want,f'SHA-256 incorrecto en {fn}'
 for r in args.entradas or []:
  for name in (fn,folder.split('.')[0]+'__'+fn):
   p=r/name
   if p.is_file():check(p);return p
 if not args.descargar:raise FileNotFoundError(fn+' ausente. Usa --entradas CARPETA o --descargar.')
 src='https://pmc-oa-opendata.s3.amazonaws.com/'+folder+'/'+fn
 args.cache.mkdir(parents=True,exist_ok=True)
 p=args.cache/fn
 if p.exists():check(p);return p
 tmp=p.with_suffix('.partial')
 print('Descarga',src,flush=True)
 with urllib.request.urlopen(src,timeout=240)as f,tmp.open('xb')as g:
  while True:
   t=f.read(1048576)
   if not t:break
   g.write(t);assert g.tell()<=size
 check(tmp);tmp.replace(p)
 return p
def podvin(path):
 w=CalamineWorkbook.from_path(str(path))
 it=iter(w.get_sheet_by_index(0).iter_rows());cols=next(it)
 names=['#Spec '+group+str(j)+'_'+str(u)for group in ['C','AD']for j in range(1,5)for u in [1,2]]
 use=[cols.index(k) for k in names];genes={A[g][0]:g for g in G+V};p={}
 for a in it:
  acc=str(a[2]).split('|')[0]
  if a[4]!='Y' or acc not in genes:continue
  label=genes[acc]
  sig=tuple(int(a[k]) for k in use)
  assert sum(sig)==a[cols.index('#Spec')]
  assert a[3]not in p or p[a[3]]==(label,sig)
  p[a[3]]=label,sig
 x={}
 for g in G+V:
  v=np.stack([cnt for name,cnt in p.values() if name==g])
  x[g]=v.reshape(len(v),8,2).sum(axis=(0,2))
 assert [int(x[g].sum())for g in G]==[453,173,174]
 # Todos los cocientes cancelan el total de espectros de la biblioteca.
 y=design({g:np.log2(t+.5)for g,t in x.items()})
 perm=np.array([[.25 if i in a else -.25 for i in range(8)]for a in itertools.combinations(range(8),4)])
 out=[]
 for g in ['VGF_SCG','VGF_SCG2','gr_ves','quita_VGF']:
  vals=perm@y[g]
  b=vals[-1]
  assert np.isclose(b,y[g][4:].mean()-y[g][:4].mean())
  p=np.mean(abs(vals)>=abs(b)-1.e-10)
  out.append(('Podvin','AD_control',g,8,b,p,100*np.expm1(b*np.log(2))))
 return out
def johnson(path,num):
 w=CalamineWorkbook.from_path(str(path))
 assert w.sheet_names[num].startswith(str(num)+'.')
 sh=w.get_sheet_by_index(num);it=iter(sh.iter_rows())
 h=[next(it)for _ in range(5)]
 bounds={2:(18,506),19:(2,534)}
 l,r=bounds[num];dx=np.array(h[3][l:r])
 assert set(dx)=={'Control','AD','AsymAD'}
 if num==2:
  co,lot,ch=np.array([v.split('.')for v in h[4][l:r]]).T
  want=set(sum(A.values(),[])+sum([v.split()for v in COV],[]))
 else:want=set(A)
 x={}
 for a in it:
  if num==2:key=a[3]
  else:key=a[0]or str(a[1]).split('|')[0]
  if key not in want:continue
  assert key not in x
  x[key]=np.asarray([float(q) if isinstance(q,(int,float)) else np.nan for q in a[l:r]])
 assert set(x)==want,(num,want-set(x))
 del w,sh,it
 gc.collect()
 out=[]
 if num==19:
  y=design(x);half=np.isfinite(y['gr_ves'])
  for g in ['gr_ves','VGF_SCG','VGF','RPH3A_pre']:
   q=y[g]
   a=q[half&(dx=='AsymAD')&np.isfinite(q)]
   b=q[half&(dx=='AD')&np.isfinite(q)]
   out.append(('ROSMAP_ARN','AsymAD_AD',g,len(a)+len(b),a.mean()-b.mean(),stats.ttest_ind(a,b,equal_var=False).pvalue,np.nan))
  return out
 for cohort in ['banner','rosmap']:
  sel=(co==cohort)&(dx!='Control')
  keep=set(lot[sel&(dx=='AD')])&set(lot[sel&(dx=='AsymAD')])
  sel&=np.isin(lot,list(keep));n=int(sel.sum())
  assert n==dict(banner=130,rosmap=228)[cohort]
  v={k:t[sel]for k,t in x.items()if np.isfinite(t[sel]).all()}
  q={g:means(v,[j for j in c if j in v])for g,c in A.items()}
  y=design(q)
  z=np.stack([means(v,t.split())for t in COV],axis=1)
  t=lot[sel];a=(dx[sel]=='AsymAD').astype(float)
  B=np.column_stack([np.ones(n)]+[(t==f).astype(float)for f in sorted(keep)[1:]]+[(z-z.mean(0))/z.std(0),a])
  assert np.linalg.matrix_rank(B)==B.shape[1]
  M=np.linalg.pinv(B)
  den=1.-(B*M.T).sum(1)
  assert den.min()>1.e-8
  for g in ['VGF_SCG','VGF_SCG2','gr_ves','quita_VGF','VGF','RPH3A_pre']:
   beta=M@y[g];b=beta[-1]
   se=np.linalg.norm(M[-1]*(y[g]-B@beta)/den)
   p=2*stats.t.sf(abs(b/se),n-B.shape[1])
   out.append((cohort,'AsymAD_AD',g,n,b,p,100*np.expm1(b*np.log(2))))
 return out
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--entradas',nargs='+',type=Path)
 ap.add_argument('--descargar',action='store_true')
 ap.add_argument('--cache',type=Path,default=Path('entradas'))
 ap.add_argument('--solo-peptidos',action='store_true')
 ap.add_argument('--salida',type=Path,default=Path('recalculo_fuentes.tsv'))
 args=ap.parse_args()
 if not __debug__:raise RuntimeError('No utilizar python -O')
 out=podvin(fetch(PUBLIC[0],args))
 if not args.solo_peptidos:
  for i in [2,19]:
   print('Johnson, hoja',i,flush=True)
   out+=johnson(fetch(PUBLIC[1],args),i)
 with args.salida.open('w',encoding='utf8',newline='')as f:
  wr=csv.writer(f,delimiter='\t',lineterminator='\n');wr.writerow(['fuente','contraste','senal','n','b','p','cambio'])
  wr.writerows(out)
 for row in out:print(row[0],row[2],row[3],round(row[4],6),round(row[5],8))
 print('Resultados',args.salida)
if __name__=='__main__':main()
