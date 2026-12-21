"""Independent test of short-window witnesses by direct comparison against event timestamps."""
from pathlib import Path
import numpy as np,pandas as pd,h5py,itertools,time,sys,hashlib
D=180*10**9
def scan(path):
 with h5py.File(path,'r') as h:
  task,animal,day=h['general/session_id'][()].decode().split('_')
  roi=h['processing/ophys/ImageSegmentation/PlaneSegmentation']
  b=h['processing/behavior/Position/xy']
  if 'timestamps' in b:
   t0,t1=b['timestamps'][[0,-1]]
  else:
   t0=b['starting_time'][()]
   t1=t0+(len(b['data'])-1)/b['starting_time'].attrs['rate']
  a=h['processing/ophys/Fluorescence/events']
  f,g=np.nonzero(a['data'][:])
  labels=a['rois'][:][g]
  times=a['timestamps'][:][f]
  good=(times>=t0)&(times<=t1)
  t=np.rint(times[good]*1e9).astype('int64');k=labels[good]
  selected=roi['accepted'][:];globalid=roi['global_cell_id'][:]
  allcells=dict(comun=(globalid,selected&(globalid!=b'')))
  if task=='OF':
   q=roi['ml_keep_probability'][:]
   allcells['prob90']=(globalid,selected&(q>=.9))
   allcells['prob98']=(globalid,selected&(q>=.98))
   allcells['todos']=(roi['cnmf_component_idx'][:],np.ones(len(q),bool))
  ans={}
  for nm,(names,ok) in allcells.items():
   use=ok[k]
   ans[nm]={'all':set(names[ok]),'active':set(names[k[use]]),'time':t[use],'cell':names[k[use]],'last':round(float(a['timestamps'][-1])*1.e9)+1}
  return int(day[-1]),ans
def window(d,s):
 assert 0<=s<=d['last']-D
 return set(d['cell'][(d['time']>=s)&(d['time']<s+D)])
def run(folder,out):
 data=[];checks=[];time0=time.time()
 for task in ['OF','CPFE','MOF','EOF']:
  def rd(tag):return pd.read_csv(out/('ca1_ct_'+task+'_'+tag+'.tsv'),sep='\t')
  proof=rd('prueba');obs=rd('casos')
  for animal,x in obs.groupby('raton'):
   paths=sorted(folder.glob('sub-'+animal+'_ses-'+task+'-*.nwb'))
   d=dict(scan(f) for f in paths)
   for u in x.itertuples():
    a=d[u.par//10][u.universo];b=d[u.par%10][u.universo]
    common=a['all']&b['all']
    earlier=window(a,0)
    later=window(b,0)
    ff=later-earlier
    old=ff&a['active']
    paired=ff&common
    assert (len(old),len(paired),len(common))==(u.ya_activas,u.aparentes,u.parejas)
    assert len(later-a['all'])+len(paired)==len(ff)
    assert len(b['all']-a['all'])+len(common)==u.final
    row=dict(tarea=task,par=u.par,universo=u.universo,raton=u.raton,ad=u.ad,mk=u.mk,
      inicial=u.inicial,final=u.final,comunes=len(common),detectadas_1=len(earlier),detectadas_2=len(later),
      aparentes=len(paired),demostradas=len(old),solo_ultima_ventana=len(later-a['all']),
      sin_evento_largo=len(paired-old),limite_inferior=len(old),limite_superior=len(old)+len(later-a['all']),todas=len(ff))
    data.append(row)
    for r in proof[(proof.par==u.par)&(proof.universo==u.universo)&(proof.raton==animal)].itertuples():
     prev=window(a,r.inicio_ns);after=window(b,r.fin_ns)
     change=(after-prev)&common
     assert len(change)==r.total and len(change&a['active'])==r.ya,(u,r)
     checks.append(1)
  print(task,len(checks),round(time.time()-time0,1),flush=True)
 g=pd.DataFrame(data)
 g.to_csv(out/'ca1_sin_pareja.tsv',sep='\t',index=False,lineterminator='\n')
 t=g.groupby(['tarea','par','universo'],as_index=False).sum(numeric_only=True).drop(columns=['ad','mk'])
 for k in ['inferior','superior']:t['pct_'+k]=100*t['limite_'+k]/t.todas
 t.to_csv(out/'ca1_sin_pareja_total.tsv',sep='\t',index=False,lineterminator='\n',float_format='%.12g')
 print(t[(t.universo=='comun')&(t.par==t.tarea.map(dict(OF=13,CPFE=13,MOF=12,EOF=14)))].round(2).to_string(index=False))
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
