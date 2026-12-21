"""Repetición inmediata y respuesta posterior, ajustando la identidad de la sonda o su clase y la carga."""
from d73_historia import *
def both(x,y,keys):
 p=centered(x,keys);q=centered(y,keys)
 a=(p*q).sum(0);b=(p*p).sum(0);ok=b>1.e-12
 if not ok.any():return
 valid=np.any(abs(p)>1.e-10,axis=1);keys,ns=np.unique(keys[valid],return_counts=True)
 return dict(b=a.sum()/b.sum(),numerador=a.sum(),den=b.sum(),unidades=int(ok.sum()),n=int(valid.sum()),total=len(x),celdas=len(ns),
   pares_minimo=int(ns.min()),celdas_dos=int((ns==2).sum()),celdas_mayor=int((ns>=3).sum()))
def project(n,i,h,q):
 t,g,y,k=eligible(n,q)
 s=trains(q);qc=np.array([quality(v)['depurar']for v in s],bool)
 v=[np.sort(x) for x in s]
 site=areas(q);ok=valid(n,q,t)
 loads=q['loads'];probe=q['probe_in_out'].astype(float);acc=q['response_accuracy'].astype(float)
 rt=t['R']-t['P'];pics=np.column_stack([q[z]for z in 'ABC'])
 assert np.array_equal(probe,(pics==q['P'][:,None]).any(axis=1))
 order=((pics==q['P'][:,None])*np.arange(1,4)).sum(1)
 out=[];pref=np.zeros((len(probe),len(v)));reliable=np.zeros_like(pref)
 for test,train in [(ok&(loads!=1),y),(ok&(loads==1),k)]:
  vv=rate(v,t['A'][train],.2,.8)
  m=np.stack([vv[g[train,0]==a].mean(0)for a in range(1,6)])
  top=exacttop(vv,g[train,0]);win=top.argmax(0)+1;diff=top.sum(0)==1
  pref[test]=((g[test,3,None]==win[None,:])&diff[None,:])
  reliable[test]=diff[None,:]
 base=rate(v,t['P'],-.4,0)
 windows={'antes':base,'inicial':rate(v,t['P'],0,.2),'sonda':rate(v,t['P'],.2,.6),'corta':rate(v,t['P'],.2,.45)}
 windows['resta']=windows['sonda']-base
 # Restrict by latency only after computing the full table. Conditioning on reaction time changes the estimand.
 rows=[]
 for win,mat in windows.items():
  methods=['todas','visibles','correctas','limpias','preferidas','interaccion','exactitud','latencia']
  if win in ['sonda','resta','antes']:methods+=['comparar_ultimas','comparar_primeras','posicion','acertadas_largas']
  for r in REG:
   incl=(site==r)
   if not incl.any():continue
   for load in [0,1,3]:
    for meth in methods:
     if meth=='posicion'and load!=3:continue
     if meth in ['comparar_ultimas','comparar_primeras']and load!=3:continue
     if meth in ['exactitud','latencia']and r!=REG[0]:continue
     mask=ok if load==0 else ok&(loads==load)
     if meth=='visibles':mask=mask&(rt>=(.45 if win=='corta'else .6))
     if meth in ['correctas','acertadas_largas']:mask=mask&(acc==1)
     if meth=='acertadas_largas':mask=mask&(rt>=.6)
     if meth=='latencia':mask=mask&(rt>0)
     if meth=='comparar_ultimas':mask=mask&((order==3)|(order==0))
     if meth=='comparar_primeras':mask=mask&((order==1)|(order==0))
     if meth=='posicion':mask=mask&np.isin(order,[1,3])
     groups=g[mask,3]*10+loads[mask]
     x=probe[mask,None]if meth!='posicion'else (order[mask,None]==3).astype(float)
     if meth in ['exactitud','latencia']:
      b=acc[mask,None]if meth=='exactitud'else np.log(rt[mask,None])
     elif meth in ['preferidas','interaccion']:
      wanted=pref[:,incl];other=reliable[:,incl]-wanted
      mask=mask&(wanted.sum(1)>0)&(other.sum(1)>0)
      groups=g[mask,3]*10+loads[mask]
      x=probe[mask,None]
      a=mat[mask][:,incl]
      b=(a*wanted[mask]).sum(1)/wanted[mask].sum(1)
      if meth=='interaccion':b=b-(a*other[mask]).sum(1)/other[mask].sum(1)
      b=b[:,None]
     else:
      take=incl&~qc if meth=='limpias'else incl
      if not take.any():continue
      b=mat[mask][:,take].mean(1,keepdims=True)
     if mask.sum()==0:continue
     w=both(x,b,groups)
     if w is None:continue
     w['unidades']=0 if meth in ['latencia','exactitud']else int(incl.sum())if meth!='limpias'else int((incl&~qc).sum())
     rows.append(dict(datos=n,ses=i,per=h,region=r,carga=load,tiempo=win,tipo=meth,**w))
 return rows
def main():
 t=[]
 for n in DATA:
  for i,h,q in ids(n):t.extend(project(n,i,h,q))
 x=pd.DataFrame(t)
 x.to_parquet(C/'sonda.parquet',index=False)
 u=table(x,['datos','region','carga','tiempo','tipo'])
 u['holm_todo']=u.groupby('datos').p.transform(adjust)
 save(u,'sonda')
 print(u.query('carga==0 and tiempo in ["antes","sonda","resta"] and tipo in ["todas","visibles","interaccion"]')[['datos','region','tiempo','tipo','personas','media','li','ls','mediana','positivas','p','holm','holm_todo']].round(5).to_string(index=False))
if __name__=='__main__':main()
