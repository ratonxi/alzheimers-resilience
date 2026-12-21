from paas_cognicion import *
from itertools import permutations
def analysis(d,bb,num):
 z=d[d.alta].copy()
 complete=z.dropna(subset=car.COPS)
 z['falta']=(~z.index.isin(complete.index)).astype(float)
 lens=[]
 for k in car.COPS:
  lens.append(dict(num=num,variable=k,n=len(z),ausentes=z[k].isna().sum(),positivos=z[k].gt(0).sum(),valores=z[k].nunique()))
 rows=[];alloc=[]
 for x in ['R_flip','flip','ATP8A1','TMEM30A','PRE','NRN1','nr_flip']:
  for mode,extra in [('normal',[]),('panel',['PRE'])]:
   if mode=='panel' and x not in ['flip','ATP8A1','TMEM30A','NRN1']:continue
   def fit(g,cc):
    f,w,no=car_models.clean_design(g,x,'cog',car.adjust(g,bb)+extra+cc)
    r=regress(f,x,'cog',w)
    return dict(n0=no,**r)
   a=fit(z,[])
   prefix=dict(tabla=num,senal=x,modo=mode)
   rows.append(dict(**prefix,quienes='50',ajuste='ninguno',**a))
   for what in car.COPS:
    v=z.dropna(subset=[what])
    rows.append(dict(**prefix,quienes='disponibles_'+what,ajuste='ninguno',**fit(v,[])))
    rows.append(dict(**prefix,quienes='disponibles_'+what,ajuste=what,**fit(v,[what])))
   keys=car.COPS
   res={}
   for n in range(5):
    for sub in combinations(keys,n):
     test=fit(complete,list(sub))
     rows.append(dict(**prefix,quienes='42',ajuste=','.join(sub) if sub else 'ninguno',**test))
     res[frozenset(sub)]=test['b']
   pieces={k:[] for k in keys}
   for order in permutations(keys):
    for i,k in enumerate(order):
     change=res[frozenset(order[:i+1])]-res[frozenset(order[:i])]
     pieces[k].append(change)
   tot=res[frozenset(keys)]-a['b'];drop=res[frozenset()]-a['b']
   terms={k:np.mean(v) for k,v in pieces.items()}
   assert np.isclose(drop+sum(terms.values()),tot)
   alloc.append(dict(**prefix,desde=a['b'],hasta=res[frozenset(keys)],cambio=tot,por_exclusion=drop,**terms))
 return rows,alloc,lens
def main():
 rows=[];u=[];v=[]
 for m in [3,5]:
  d,b,x,j,c=carlyle(m)
  t,s,z=analysis(d,b,m)
  rows+=t;u+=s;v+=z
 df=pd.DataFrame(rows);g=pd.DataFrame(u)
 save(df,'angular_separa');save(g,'angular_descompone');save(v,'angular_disponibles')
 print(report(df.query("senal=='R_flip' and quienes in ['50','42'] and (ajuste in ['ninguno','tdp','lewy','macro','micro','lewy,tdp,macro,micro'])"),'tabla quienes ajuste n0 n b r p mejora',4))
 print(report(g.query("senal in ['R_flip','flip']"),None,4))
 print(report(pd.DataFrame(v).head(4)))
if __name__=='__main__':main()
