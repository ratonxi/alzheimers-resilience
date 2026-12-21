"""Agrupamiento a igualdad del número exacto de disparos al presentar una imagen. No identifica canales ni tipo celular."""
from d73_base import *
def delayed(n,q):
 assert n=='001187'
 t=clocks(q)
 p=np.column_stack([q[k]for k in 'ABC']);on=np.column_stack([t[k]for k in 'ABC'])
 rows,cols=np.where(p>0)
 image=p[rows,cols]
 assert np.unique(image).size==len(image)
 kk=q['l_PicIDs'];assert np.unique(kk).size==len(kk)
 twice=q['l_num_times_shown'];scores=q['l_confidence']
 present=np.isin(kk,image);old=(q['l_new_old']==1)
 correct=q['l_response_accuracy']
 validmask=old&present&np.isin(scores,np.arange(1,7))
 u=np.flatnonzero(validmask)
 assert np.array_equal((scores[u]>=4),correct[u].astype(bool))
 j=pd.Index(image).get_indexer(kk[u]);assert min(j)>=0
 tr=rows[j];col=cols[j];yes=(kk[u]==q['P'][tr])
 assert np.array_equal(q['l_load'][u],q['loads'][tr])
 assert np.array_equal(twice[u],1+np.isin(kk[u],q['P']))
 assert np.all(q['l_timestamps_PicOnset'][u]>on[tr,col])
 return pd.DataFrame(dict(salida=on[tr,col],indice=u,vez=tr,pos=col+1,clase=kk[u].astype(int)//100,prueba=twice[u].astype(int)-1,
    inmediata=yes.astype(int),carga=q['loads'][tr],acierto=correct[u],alta=(scores[u]==6).astype(int),antes=t['P'][tr]-.8,
    posterior=q['l_timestamps_PicOnset'][u],acierto_inmediato=q['response_accuracy'][tr]))
def immediate(n,q):
 t,g,y,k=eligible(n,q)
 return pd.DataFrame(dict(salida=t['A'][y],indice=y,vez=y,pos=1,clase=g[y,0],prueba=q['probe_in_out'][y],
   inmediata=q['probe_in_out'][y],carga=1,acierto=q['response_accuracy'][y],alta=0,antes=t['P'][y]-.8))
def scan(d,seq,site,window='imagen'):
 delta=0.2 if window=='imagen'else 0.
 col='salida'if window=='imagen'else 'antes'
 spans=d[col].to_numpy(dtype=float)
 start=spans+delta;end=spans+(1. if window=='imagen'else .8)
 records=[]
 for iu,v0 in enumerate(seq):
  if site[iu] not in REG:continue
  vv=np.sort(v0)
  meta=quality(v0)
  a=np.searchsorted(vv,start);b=np.searchsorted(vv,end)
  for j in np.flatnonzero(b-a>=2):
   obs=vv[a[j]:b[j]]
   g=np.diff(obs)*1000
   # Compare within the stated half-open time interval. 1e-8 ms is below the acquisition resolution.
   g=np.round(g,8);p=g>=1.5
   pair=p&(g<10.)
   hits=obs-start[j]
   h1=int(sum(hits<.2));h2=int(sum(hits<.4));h3=int(sum(hits<.6))
   records.append((j,iu,site[iu],meta['depurar'],len(obs),int(pair.any()),int((p&(g<6.)).any()),int((p&(g<15.)).any()),
    int(((g>=2.)&(g<10.)).any()),int(((g>=20.)&(g<30.)).any()),int(((g>=50.)&(g<60.)).any()),
    int((pair[:-1]&pair[1:]).any()),h1,h2,h3))
 z=pd.DataFrame(records,columns='ix unidad region excluir eventos r10 r6 r15 r2 c20 c50 t3 n1 n2 n3'.split())
 return z.join(d,on='ix',validate='m:1')if len(z)else z
def packed(n,i,h,q):
 v=trains(q);areas0=areas(q)
 jobs=[('inmediata',immediate(n,q),'imagen')]
 if n==DATA[0]:
  c=delayed(n,q);jobs+=[('diferida',c,'imagen'),('demora',c[c.carga==1].reset_index(drop=True),'antes')]
 for task,s,win in jobs:
  z=scan(s,v,areas0,win)
  if z.empty:continue
  z['ses']=i;z['per']=h;z['tarea']=task;z['datos']=n
  yield z
def score(t,y='acierto',x='r10',extra=()):
 if not len(t):return
 keys=['unidad','eventos','carga','prueba']+list(extra)
 group=t.groupby(keys,sort=False).ngroup().to_numpy()
 m=t[x].to_numpy(float);v=t[y].to_numpy(float)
 n=np.bincount(group);p=np.bincount(group,m);r=np.bincount(group,v)
 f=(p>0)&(p<n);live=f[group]
 if not live.any():return
 a=m-(p/n)[group];b=v-(r/n)[group];weight=p*(n-p)/n
 top=a@b;den=a@a
 assert np.isclose(den,weight.sum())and np.isfinite(top)
 return dict(b=top/den,numerador=top,den=den,n=int(live.sum()),imagenes=t['indice'][live].nunique(),unidades=t['unidad'][live].nunique(),
    mixtas=f.sum(),informativas=(f&(r>0)&(r<n)).sum(),rastros=len(t),con=int(m[live].sum()),clave_total=len(n))
def analyse(d):
 results=[]
 for keys,t in d.groupby(['datos','ses','per','tarea','region'],sort=True):
  n,i,h,task,area=keys
  def run(name,subset=t,**kwargs):
   v=score(subset,**kwargs)
   if v is not None:results.append(dict(datos=n,ses=i,per=h,tarea=task,region=area,tipo=name,**v))
  run('base')
  run('limpias',t[t.excluir==0])
  if task!='diferida':continue
  for x in ['r6','r15','r2','c20','c50','t3']:run(x,x=x)
  run('alta',y='alta')
  run('categoria',extra=['clase'])
  run('posicion',extra=['pos'])
  run('mitades',extra=['n2'])
  run('cuartos',extra=['n1','n2','n3'])
  run('unica',t[t.prueba==0]);run('repetida',t[t.prueba==1])
  run('dos',t[t.eventos==2]);run('tres_o_mas',t[t.eventos>=3])
  run('carga1',t[t.carga==1]);run('carga3',t[t.carga==3])
  run('inmediata_separada',extra=['inmediata'])
  run('ensayo_correcto',t[t.acierto_inmediato==1])
 return pd.DataFrame(results)
def groupstats(d):
 rows=[]
 for labels,t in d.groupby(['datos','tarea','region','tipo']):
  n,x,r,k=labels
  assert not t.duplicated(['per','ses']).any()
  y=t.groupby('per').b.mean()
  if len(y)<2:continue
  cont=est(y.values)
  # Sum of distinct images within contributing sessions; not a new count of independent observations.
  s={c:int(t[c].sum())for c in ['n','imagenes','unidades','mixtas','informativas','rastros','con','clave_total']}
  rows.append(dict(datos=n,tarea=x,region=r,tipo=k,sesiones=len(t),**cont,**s,pesada=t.numerador.sum()/t.den.sum()))
 res=pd.DataFrame(rows)
 res['holm']=res.groupby(['datos','tarea']).p.transform(adjust)
 res['holm_todo']=res.groupby('datos').p.transform(adjust)
 return res
def main():
 target=C/'rafagas.parquet'
 if not target.exists() or '--repetir'in sys.argv:
  batches=[]
  for n in DATA:
   for i,h,q in ids(n):batches.extend(packed(n,i,h,q))
  d=pd.concat(batches,ignore_index=True)
  d.to_parquet(target,index=False)
 else:d=pd.read_parquet(target)
 print('Observaciones por estímulo y unidad con dos o más disparos',len(d),flush=True)
 x=analyse(d);x.to_parquet(C/'resultados_rafagas.parquet',index=False)
 r=groupstats(x)
 save(r,'rafagas')
 print(r.query('tipo=="base" or (tarea=="diferida" and region=="hippocampus")')[['datos','tarea','region','tipo','personas','sesiones','unidades','imagenes','media','li','ls','mediana','positivas','p','holm','pesada']].round(5).to_string(index=False))
if __name__=='__main__':main()
