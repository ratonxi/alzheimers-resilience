"""Cotas de redetección en ventanas continuas. Requiere solo NumPy, h5py y python estándar."""
from ca1_ventanas import write
import json,h5py,numpy as np,hashlib,itertools,argparse,csv
from pathlib import Path
from collections import defaultdict
TICK=10**9
WIDTH=180*TICK
def read1(path,verify=True):
 if verify:
  ref=json.loads(path.with_name(path.name+'.meta.json').read_bytes())['digest']['dandi:sha2-256']
  with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==ref
 with h5py.File(path,'r') as h:
  task,animal,day=h['general/session_id'][()].decode().split('_')
  ad=int('5xFAD' in h['general/subject/genotype'][()].decode())
  mk=int('MK-801' in h['general/subject/description'][()].decode()) if task in ('OF','CPFE') else -1
  assert h['general/subject/subject_id'][()].decode()==animal
  seg=h['processing/ophys/ImageSegmentation/PlaneSegmentation']
  e=h['processing/ophys/Fluorescence/events']
  fs=e['timestamps'][:]
  assert 'non-zero' in e.attrs.get('description') and np.all(np.diff(fs)>0)
  pt=h['processing/behavior/Position/xy']
  if 'timestamps' in pt:lo,hi=pt['timestamps'][[0,-1]]
  else:
   lo=pt['starting_time'][()]
   hi=lo+(pt['data'].shape[0]-1)/pt['starting_time'].attrs['rate']
  t=np.rint(fs*TICK).astype(np.int64)
  assert np.max(np.abs(t-fs*TICK))<=.501 and np.min(np.diff(t))>0
  stop=t[-1]+1
  live=(fs>=lo)&(fs<=hi)
  raw=e['data'][:];J=e['rois'][:];assert len(J)==len(set(J.tolist())) and J.min()>=0 and J.max()<len(seg['id'])
  active=seg['accepted'][:];cell=seg['global_cell_id'][:].astype('U')
  assert len(np.unique(cell[cell!='']))==np.sum(cell!='') and (active[cell!='']).all()
  byroi=[np.empty(0,np.int64)]*len(active)
  for j,k in enumerate(J):byroi[k]=t[live&(raw[:,j]!=0)]
  ids={k:j for j,k in enumerate(cell) if k!=''}
  if 'cell_registration' in h['analysis']:
   rr=h['analysis/cell_registration'][day][:]
   key=seg['cellmap_number'][:]
   for j,rn in enumerate(rr):
    if rn:
     assert key[ids[animal+'_'+task+'_'+str(j+1)]]==rn
   assert int((rr>0).sum())==len(ids)
  m=dict(tarea=task,raton=animal,ses=int(day[1:]),ad=ad,mk=mk,aceptadas=active.sum(),id=len(ids),sin_fila=(~np.isin(np.flatnonzero(active),J)).sum(),seg=stop/TICK)
  sets={'comun':{cid:byroi[j] for cid,j in ids.items()}}
  if task=='OF':
   qual=seg['ml_keep_probability'][:]
   assert np.array_equal(active,qual>=.72)
   sets['prob90']={cid:byroi[j] for cid,j in ids.items() if qual[j]>=.90}
   sets['prob98']={cid:byroi[j] for cid,j in ids.items() if qual[j]>=.98}
   allid=seg['cnmf_component_idx'][:]
   assert len(set(allid.tolist()))==len(allid)
   sets['todos']=dict(zip(allid,byroi))
  return m,sets,stop
def states(obs,T,w=WIDTH):
 # [s,s+w) contiene el evento e si y solo si e-w < s <= e. Al cruzar una frontera el estado cambia POR LA DERECHA.
 # [0,T-w] para los comienzos. T está un ns por encima del último instante medido.
 assert T>w
 H={};v0=np.zeros(len(obs),np.int8)
 for j,y in enumerate(obs):
  if not len(y):continue
  assert y.min()>=0 and y.max()<T and np.all(np.diff(y)>0)
  first=y[np.r_[True,np.diff(y)>w]]-w
  last=y[np.r_[np.diff(y)>w,True]]
  v0[j]=first[0]<0
  for x in first[(first>=0)&(first<T-w)]:H.setdefault(int(x),[]).append((j,1))
  for x in last[(last>=0)&(last<T-w)]:H.setdefault(int(x),[]).append((j,-1))
 edges=sorted(H)
 starts=np.array([0]+[k+1 for k in edges],np.int64)
 m=np.zeros((len(starts),len(obs)),np.int8)
 m[0]=v0
 for i,k in enumerate(edges):
  for j,b in H[k]:m[i+1,j]+=b
 M=np.cumsum(m,axis=0,dtype=np.int16)
 assert M.max()<=1 and M.min()>=0 and starts[-1]<=T-w
 # Peso de cada estado con desplazamiento continuo uniforme (los extremos puntuales tienen medida cero).
 t=np.array([0]+edges+[T-w],float);mass=np.diff(t)/(T-w)
 assert np.isclose(mass.sum(),1.)
 return M.astype(bool),starts,mass
def calc(m,ss,n,ee,subset='comun'):
 one=set(ss[1][subset]);other=set(ee[1][subset]);ids=sorted(one&other)
 row=dict(tarea=m['tarea'],raton=m['raton'],ad=m['ad'],mk=m['mk'],par=10*m['ses']+n['ses'],universo=subset,
          inicial=len(one),final=len(other),parejas=len(ids))
 assert ids,(m['raton'],subset)
 a=[ss[1][subset][k] for k in ids];b=[ee[1][subset][k] for k in ids]
 x,u,ma=states(a,ss[2]);y,v,mb=states(b,ee[2])
 nil=np.array([len(z)==0 for z in a])
 z=(~x).astype(np.float32)@y.T.astype(np.float32)
 assert np.all(z==np.rint(z))
 z=z.astype(np.int32)
 zero=y[:,nil].sum(1)
 L=z.argmin(0);U=z.argmax(0);col=np.arange(len(v))
 lo=z[L,col];hi=z[U,col]
 assert (lo>=zero).all()
 row.update(pasos1=len(u),pasos2=len(v),aparentes=int(z[0,0]),ya_activas=int(z[0,0]-zero[0]),sin_evento=int(zero[0]),total_solo_final=int((nil&np.array([len(t)>0 for t in b])).sum()),
  esperanza=ma@z@mb,esperanza_previas=ma@z@mb-zero@mb,minimas=lo.min(),maximas=hi.max(),previas_min=(lo-zero).min(),previas_max=(hi-zero).max())
 ext=dict(lo=lo,hi=hi,zero=zero,u0=u[L],u1=u[U],v=v)
 return row,ext
def extremo(data,upper=False):
 method=np.argmax if upper else np.argmin
 pref=('hi','u1') if upper else ('lo','u0')
 # Aritmética entera. Para una fracción r/s se extrema s*previas-r*aparentes.
 def evaluate(r,s):
  arr=[];witness=[]
  for row,t in data:
   q=t[pref[0]];z=t['zero'];delta=(s-r)*q-s*z
   j=method(delta)
   arr.append((int(delta[j]),int(q[j]-z[j]),int(q[j])))
   witness.append(dict(raton=row['raton'],inicio_ns=int(t[pref[1]][j]),fin_ns=int(t['v'][j]),total=int(q[j]),ya=int(q[j]-z[j])))
  return tuple(map(sum,zip(*arr))),witness
 init=0 if upper else 1
 best=(init,1);rec=None
 for it in range(500):
  (err,p,n),which=evaluate(*best)
  if err==0:
   if n>0:rec=(p,n,which)
   break
  assert n>0
  best=(p,n);rec=(p,n,which)
 if rec is None:
  # Con empate en cero pueden elegirse solo pares con denominador nulo. Si la cota ya es extrema
  # (mínimo 1 o máximo 0), cualquier testigo con conteo positivo da esa misma fracción.
  which=[]
  for row,t in data:
   j=np.argmax(t['hi'])
   which.append(dict(raton=row['raton'],inicio_ns=int(t['u1'][j]),fin_ns=int(t['v'][j]),total=int(t['hi'][j]),ya=int(t['hi'][j]-t['zero'][j])))
  p=sum(z['ya'] for z in which);n=sum(z['total'] for z in which)
  if not n:return None
  assert p==init*n
  rec=(p,n,which)
 p,n,which=rec
 (err,_,_),_=evaluate(p,n)
 assert err==0 and n>0
 # Verificación alternativa: máximo de casos sin evento entre todos los denominadores mediante una tabla de costes
 # de pequeña dimensión usando la restricción de conjuntos, se ejecuta en el archivo de prueba.
 return p,n,which
def solve(rows):
 answers=[];pruebas=[]
 for (task,par,subset),arr in rows.items():
  gs=[('todos',arr)]
  if subset=='comun' and task in ('OF','CPFE'):
   gs+=[('5xFAD',[x for x in arr if x[0]['ad']==1]),('WT',[x for x in arr if x[0]['ad']==0])]
   for i in [0,1]:
    for j in [0,1]:
     gs.append((('5xFAD' if i else 'WT')+('_MK' if j else '_veh'),[x for x in arr if x[0]['ad']==i and x[0]['mk']==j]))
  for group,data in gs:
   assert len(data)>0
   basic=dict(tarea=task,par=par,universo=subset,grupo=group)
   rr=basic.copy();rr.update(animales=len(data))
   for j in ['parejas','aparentes','ya_activas','sin_evento','total_solo_final','esperanza','esperanza_previas','minimas','maximas','previas_min','previas_max']:rr[j]=sum(x[0][j] for x in data)
   rr['pct_antes']=100*rr['ya_activas']/rr['aparentes'] if rr['aparentes'] else ''
   rr['pct_promedios']=100*rr['esperanza_previas']/rr['esperanza'] if rr['esperanza'] else ''
   for which in ['min','max']:
    ans=extremo(data,which=='max')
    if ans:
     p,n,w=ans
     rr['pct_'+which]=100*p/n;rr['num_'+which]=p;rr['den_'+which]=n
     pruebas.extend(basic|dict(extremo=which)|v for v in w)
    else:
     rr['pct_'+which]=rr['num_'+which]=rr['den_'+which]=''
   answers.append(rr)
 return answers,pruebas
def study(folder,out,task='OF',verify=True):
 obs=defaultdict(list);ind=[];meta=[];bounds=[]
 paths=sorted(folder.glob('sub-*_ses-'+task+'-*_behavior+image+ophys.nwb'))
 for animal,ps in itertools.groupby(paths,key=lambda p:p.name.split('_')[0]):
  day=[read1(p,verify) for p in ps]
  meta.extend(m[0] for m in day)
  assert len(day)==dict(OF=3,CPFE=2,MOF=2,EOF=4)[task]
  assert len(set((x[0]['ad'],x[0]['mk']) for x in day))==1
  for i,j in itertools.permutations(range(len(day)),2):
   for subset in day[i][1]:
    if subset!='comun' and (i,j)!=(0,len(day)-1):continue
    row,t=calc(day[i][0],day[i],day[j][0],day[j],subset)
    ind.append(row)
    obs[(task,row['par'],subset)].append((row,t))
    # Frontera factible por número de "nuevas" realmente sin evento. Suficiente para un certificado por DP.
    for q in np.unique(t['zero']):
     h=t['zero']==q
     bounds.append(dict(tarea=task,par=row['par'],universo=subset,raton=row['raton'],sin_evento=q,lo=t['lo'][h].min(),hi=t['hi'][h].max()))
 assert len(meta)==dict(OF=63,CPFE=50,MOF=24,EOF=64)[task]
 a,b=solve(obs)
 for nm,p in [('sesiones',meta),('casos',ind),('grupos',a),('prueba',b),('frontera',bounds)]:
  if nm=='sesiones':
   for r in p:r['etiquetadas']=r.pop('id')
  write(out/('ca1_ct_'+task+'_'+nm+'.tsv'),p)
 print(task,len(paths),len(ind),[{k:r[k] for k in ['grupo','par','parejas','aparentes','ya_activas','pct_min','pct_max']} for r in a if r['universo']=='comun' and r['grupo']=='todos' and r['par']==dict(OF=13,CPFE=13,MOF=12,EOF=14)[task]],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('folder',type=Path);p.add_argument('out',type=Path)
 p.add_argument('--tasks',nargs='+',default=['OF','CPFE','MOF','EOF'])
 opt=p.parse_args()
 opt.out.mkdir(exist_ok=True,parents=True)
 for task in opt.tasks:study(opt.folder,opt.out,task)
