"""Cotejar espectros ya asignados en PXD037367. No genera secuencias. Solo archivos privados de trabajo."""
from vf_raw_cotejar import *
from collections import defaultdict
TRACK='VGF CCK APP SST CHGA CHGB SCG2 SCG3 TAC1'.split()
def tables(src,root):
 from vf_msf_resumir import loadq,matrix,assignments,from_msf
 m,x,f,a,b=loadq(src)
 d=matrix(a,b);f['n']=f.codigo.map(pd.Series(d.n,index=d.keys))
 plan=assignments(src[0],m)
 selected=f.unica&f.n.eq(102)&f.gen.isin(TRACK)
 assert (f.gen[selected].eq('CCK')).sum()==(f.gen[selected].eq('VGF')).sum()==14
 truth=[];library=[]
 for k in range(1,4):
  w,hh,ix,info,graph=from_msf(root,k,m,plan)
  cols=['corrida','FirstScan','fila','Charge','MassOverCharge','RetentionTime']
  q=w[w.psm&~w.duplicado].copy()
  q=q[~q.duplicated(['corrida','FirstScan'],keep=False)]
  truth.append(q[cols].assign(lote=k))
  b=w[w.base&w.fila.isin(f.index[selected])][cols].copy()
  b['lote']=k
  library.append(b)
 library=pd.concat(library,ignore_index=True);truth=pd.concat(truth,ignore_index=True)
 assert not library.duplicated(['corrida','FirstScan']).any()
 return f,plan,library,truth
def pattern(h,i):
 t=h.scan(int(i))
 mz,y=np.asarray(t['mz']),np.asarray(t['intensity'])
 ix=np.flatnonzero((mz>150)&(y>0));ix=ix[np.argsort(-y[ix],kind='stable')[:60]];ix=ix[np.argsort(mz[ix])]
 q=np.sqrt(y[ix].astype(float));q=q/np.linalg.norm(q)if len(q)else q
 return mz[ix].astype(float),q
def compare(test,ref,mov=0):
 u,v=test;x,y=ref
 if min(len(x),len(u))<8:return 0.,0
 j=np.searchsorted(x,u+mov)
 a=np.maximum(j-1,0);b=np.minimum(j,len(x)-1)
 idx=np.where(abs(x[a]-u-mov)<abs(x[b]-u-mov),a,b)
 ok=np.flatnonzero(np.abs(x[idx]-u-mov)<=.015)
 if not len(ok):return 0.,0
 products=v[ok]*y[idx[ok]]
 if np.any(np.diff(idx[ok])==0):
  per=np.zeros(len(y));np.maximum.at(per,idx[ok],products)
  return float(per.sum()),int((per>0).sum())
 return float(products.sum()),len(ok)
def train(root,lib):
 d={}
 for filename,w in lib.groupby('corrida'):
  h=opentfraw.RawFile(str(root/'raw'/(filename+'.raw')))
  for t in w.itertuples():d[t.Index]=pattern(h,t.FirstScan)
  del h
 assert len(d)==len(lib)
 return d
def candidates(u,sub,offset):
 # Misma carga, ventana de tiempo y masa de precursor. Los tiempos se comparan en minutos.
 ind=defaultdict(list)
 arr=sub.MassOverCharge.to_numpy()
 for ch,w in sub.groupby('Charge'):
  ix=np.flatnonzero(u.charge.eq(ch))
  ix=ix[np.argsort(u.precursor_mz.to_numpy()[ix])]
  m=u.precursor_mz.to_numpy()[ix];r=u.retention_time.to_numpy()[ix];s=u.scan_number.to_numpy()[ix]
  n=w.MassOverCharge.to_numpy()+offset
  lo,hi=np.searchsorted(m,np.array([n*(1-1.e-5),n*(1+1.e-5)]))
  for i,t,a,b in zip(w.index,w.RetentionTime,lo,hi,strict=True):
   if b<=a:continue
   for j in np.flatnonzero(abs(r[a:b]-t)<=5.)+a:ind[int(s[j])].append(i)
 return ind
def compare_file(root,spec,sub,k,p,cache):
 dest=cache/(p+'.parquet')
 if dest.exists():return pd.read_parquet(dest)
 h=opentfraw.RawFile(str(root/'raw'/(p+'.raw')))
 u=pd.read_parquet(root/'resumen_raw'/(p+'.parquet'))
 q=u.set_index('scan_number');lookup=sub.to_dict(orient='index')
 rows=[]
 for shift in [0.,3.7,-3.7]:
  ind=candidates(u,sub,shift)
  for scan in sorted(ind):
   x=pattern(h,scan)
   for mov in ([0.,5.3,-5.3]if shift==0 else [0.]):
    flat=[]
    for i in ind[scan]:
     z,n=compare(x,spec[i],mov)
     if n<8:continue
     flat.append((z,n,i,lookup[i]['lote'],lookup[i]['fila']))
    if not flat:continue
    flat.sort(reverse=True)
    z,n,ref,lp,j=flat[0]
    other=max([c[0]for c in flat if c[-1]!=j],default=0.)
    ext=max([c[0]for c in flat if c[-1]==j and c[-2]!=lp],default=0.)
    m=lookup[ref]['MassOverCharge']+shift
    rows.append(dict(lote=k,run=p,scan=scan,desvio=shift,traslado=mov,nref=len(ind[scan]),sim=z,n=n,otra=other,otra_ref=ext,fila=j,delta=abs(q.at[scan,'retention_time']-lookup[ref]['RetentionTime']),ppm=1e6*abs(q.at[scan,'precursor_mz']/m-1)))
 t=pd.DataFrame(rows)
 assert ((t.sim<=1.00001)&(t.ppm<=10.001)&(t.delta<=5)).all()
 tmp=dest.with_suffix('.tmp');t.to_parquet(tmp,index=False);tmp.replace(dest)
 return t
def validate(root,src,out):
 f,plan,lib,truth=tables(src,root)
 cache=root/'comparacion';cache.mkdir(exist_ok=True)
 print('Referencias',len(lib),len(truth),flush=True)
 spec=train(root,lib)
 rows=[];summary=[]
 for k in range(1,7):
  sub=lib[lib.lote.ne(k)]
  for p in sorted(plan['TMT%02d'%k]):
   t=compare_file(root,spec,sub,k,p,cache)
   rows.append(t)
   print(k,p,len(t),flush=True)
 allc=pd.concat(rows,ignore_index=True)
 allc['gen']=allc.fila.map(f.gen)
 lab=truth[['corrida','FirstScan','fila']].rename(columns={'corrida':'run','FirstScan':'scan','fila':'correcta'})
 lab['real']=lab.correcta.map(f.gen)
 allc=allc.merge(lab,how='left',on=['run','scan'],validate='m:1')
 allc['anotada']=allc.correcta.ge(0)
 allc['coincide']=allc.anotada&allc.gen.eq(allc.real)
 allc['misma_forma']=allc.anotada&allc.correcta.eq(allc.fila)
 for lim in [.70,.80,.90]:
  for nmin in [1,2]:
   ok=allc.sim.ge(lim)&(allc.sim-allc.otra).ge(.10)
   if nmin==2:ok=ok&allc.otra_ref.ge(lim)
   for label,x in [('todo',allc[ok]),('dos',allc[ok&allc.gen.isin(['VGF','CCK'])])]:
    for k in [1,2,3,4,5,6,0]:
     a=x[x.lote.eq(k)]if k else x
     y=a[a.desvio.eq(0)&a.traslado.eq(0)]
     summary.append(dict(gen=label,sim_min=lim,min_lotes=nmin,lote=k,total=len(y),etiquetados=y.anotada.sum(),concordantes=y.coincide.sum(),misma_forma=y.misma_forma.sum(),
      controles_positivos=len(a)-len(y),traslado=a.traslado.ne(0).sum(),desvio=a.desvio.ne(0).sum(),formas=y.fila.nunique(),vgf=(y.gen=='VGF').sum(),cck=(y.gen=='CCK').sum()))
 w=pd.DataFrame(summary)
 w.to_csv(out/'vf_raw_consistencia.tsv',sep='\t',index=False)
 print(w[(w.sim_min==.7)&w.gen.eq('todo')].to_string(index=False),flush=True)
 return w
if __name__=='__main__':
 from origenes import C,F,A,R
 validate(C/'msf_21323',[F,A/'literatura'],R)
