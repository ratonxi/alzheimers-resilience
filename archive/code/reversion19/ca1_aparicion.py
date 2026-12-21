from ca1_ventanas import input_files,read0
from ca1_continuas import read1
from pathlib import Path
import numpy as np,pandas as pd
def generate(folder,root):
 def tab(k):
  return pd.read_csv(root/(k+'.tsv'),sep='\t')
 ref=tab('ca1_ct_OF_casos').query("universo=='comun' & par==13").set_index('raton')
 info=tab('ca1_ventana_pares').query('par==13 & segundos==180').set_index('raton')
 draws=[];firsts=[];tot=[]
 for animal,paths in input_files(folder).items():
  k=ref.loc[animal]
  p=info.loc[animal]
  y=[];u=[];total=[]
  for j in [0,2]:
   labs,t,dur,prefix,seconds,end=read0(paths[j])
   one=read1(paths[j])
   meta,sets=one[:2]
   events=sets['comun']
   assert set(labs)=={s.encode() for s in events} and meta['raton']==animal
   first=[]
   for b in labs:
    x=events[b.decode()]
    f=int(x[0]//10**9)+1 if len(x) else 0
    first.append(f)
   first=np.array(first)
   a=(prefix[:,180:]-prefix[:,:-180]).T[:486]>0
   assert np.array_equal(a[0],(first>0)&(first<=180)) and np.array_equal(first>0,t>0)
   y.append(a);u.append(first);total.append(t)
  ini,last=y;fir,_=u
  for i,q in enumerate(zip(ini,last)):
   s,t=q
   new=(~s)&t;old=(~s)&t&(fir>0);lost=s&(~t)
   if i==0:
    assert new.sum()==k.aparentes and old.sum()==k.ya_activas and lost.sum()==p.perdidas
    for z,b in zip(fir[new],total[0][new]):firsts.append(dict(raton=animal,ad=k.ad,mk=k.mk,hasta_s=z,cuantos=b))
   draws.append(dict(raton=animal,ad=k.ad,mk=k.mk,inicio=i,n=len(s),ambas=(s&t).sum(),nuevas=new.sum(),ya=old.sum(),perdidas=lost.sum()))
  tot.append(dict(raton=animal,ad=k.ad,mk=k.mk,n=len(fir),act1=sum(fir>0),act3=sum(u[1]>0),total1=sum(total[0]),total3=sum(total[1])))
 x=pd.DataFrame(draws);f=pd.DataFrame(firsts);h=pd.DataFrame(tot)
 assert len(f)==236 and (f.hasta_s>0).sum()==227 and h.n.sum()==4903
 g=tab('ca1_inicio').query("modo=='comun' & medida=='activa'")
 a=100*(x.nuevas-x.perdidas)/x.n
 assert np.allclose(a.groupby(x.inicio).mean(),g.todos)
 assert np.allclose(a[x.ad.eq(1)&x.mk.eq(1)].groupby(x.inicio).mean(),g.FAD_MK)
 for k,t in [('aparicion',x),('primera_deteccion',f),('actividad_larga',h)]:
  t.to_csv(root/('ca1_'+k+'.tsv'),sep='\t',index=False,lineterminator='\n')
 print('grupo n detecciones acumuladas en 210, 240, 300, 360, 450, 600, 720 s, mediana, n con 5+ eventos')
 for j in [f,f[f.ad==1],f[f.ad==0]]:
  print(len(j),[int(j.hasta_s.between(1,u).sum()) for u in [210,240,300,360,450,600,720]],j[j.hasta_s>0].hasta_s.median(),int((j.cuantos>=5).sum()))
 print(h[['n','act1','act3','total1','total3']].sum())
if __name__=='__main__':
 import sys
 here=Path(__file__).parent
 generate(Path(sys.argv[1]) if len(sys.argv)>1 else here/'datos'/'dandi47',Path(sys.argv[2]) if len(sys.argv)>2 else here/'res')
