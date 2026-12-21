from gvd_cognicion import *
from boston_concordancia import traits,MATCH
from mpc_local import estimates
from dos_mapas import map_data
from map1b_espacio import exact_change
from mpc_proteina import protein_fit
from razon_trayectoria import dataw
PANEL=['SP','SP797','GVD_AT8','GVD_AT8_797','Rata','Humano']
def main_weights():return {s:y for s,y in references0().items() if s in PANEL}
def bulk():
 rows=[]
 for k in ALL_H:
  d,x,cc=data0(k)
  score,_=indicators(k,x,False)
  u=d.join(score)
  xs=['mapt','appAB'] if k in FR else ['tau354','APP17solo']
  for key in xs:
   adj=[s for s in cc['local'] if s!=key]
   for tag,extra in [('simple',[]),('libre',['libre']),('sinapsis',['libre','c_Neuro','PRE'])]:
    for s in PANEL:
     z=protein_fit(u,adj+extra,key,s,k not in UW)
     if z:rows.append(dict(area=k,senal=s,predictor=key,ajuste=tag,**z))
  print('tejido',k,flush=True)
 a=pd.DataFrame(rows);a['q']=bh(a.p);save(a,'sp_patologia')
 print(report(a[a.senal.eq('SP')&a.ajuste.eq('libre')&a.predictor.isin(['tau354','mapt'])],'area predictor n r r_rangos p q'))
def itg():
 ann,tr=map_data()
 t=ann.ac.str.split('-').str[0].map(accessions()).fillna(ann.gen)
 res=[];between_groups=[]
 for yr,dx,mid,half in tr:
  z=mid+half;w=mid-half
  q=[pd.DataFrame(a).groupby(t).mean().T for a in [z,w]]
  for tag,val in main_weights().items():
   ans,n=axis0(q[0],val);other,n2=axis0(q[1],val)
   groups=[('AD',dx),('MCI',~dx),('todos',np.ones(len(dx),bool))] if yr==2026 else [('LOAD',dx)]
   for lab,ix in groups:
    rr=exact_change((ans-other).loc[ix])
    res.append(dict(serie=yr,grupo=lab,senal=tag,genes=n,**rr))
   # ADD: 2025 non-lesional control samples only. No test of a nonexistent control plaque.
   for compartment,scores in [('entorno',other)]+([('placa',ans)] if yr==2026 else []):
    vals=pd.DataFrame({'dx':dx.astype(int),'score':scores})
    r=regress(vals,'dx','score');between_groups.append(dict(serie=yr,compartimento=compartment,senal=tag,genes=n,**r,**scale(r,np.log(2.))))
 z=pd.DataFrame(res);z['q']=bh(z.p)
 v=pd.DataFrame(between_groups);v['q']=bh(v.p)
 save(z,'sp_placa');save(v,'sp_entre_dx')
 print(report(z[z.grupo.isin(['todos','LOAD'])],'serie grupo senal genes n positivos porc p q'))
def rna():
 rows=[]
 for stem in MATCH:
  a,b=[traits(stem,centro) for centro in ['S','B']]
  common=a[2][a[2].ge(5)].index.intersection(b[2][b[2].ge(5)].index)
  for tag,val in main_weights().items():
   for centre,(d,u,med,cc) in [('Seattle',a),('Boston',b)]:
    score,n=axis0(u[common],val)
    df=d.copy();df['score']=score
    for model,z in [('local',cc),('edad_sexo',['edad','mujer'])]:
     r=estimates(df,'lesion','score',z)
     if r:rows.append(dict(celula=stem,centro=centre,modelo=model,senal=tag,genes=n,**r))
  print('RNA',stem,flush=True)
 a=pd.DataFrame(rows);a['q']=bh(a.p)
 save(a,'sp_itg_rna')
 print(report(a[a.senal.eq('SP')&a.modelo.eq('local')],'celula centro genes n r p q'))
def cognition0():
 rows=[]
 w0=dataw()
 s10=pd.read_parquet(C/'larga_intervalos.parquet').query("rasgo=='cogng_random_slope'").copy()
 assert len(s10)>7000
 s10['ac']=s10.proteina.str.split('|').str[-1]
 for label,t in list(w0.groupby(['cohorte','modelo']))+[(('S10',0),s10)]:
  area,adj=label
  t=t.copy()
  t['name']=t.ac.str.split('-').str[0].map(accessions()).fillna(t.gen)
  x=t.dropna(subset=['name']).groupby('name').r.mean()
  for tag,q in main_weights().items():
   g=x.index.intersection(q.index)
   d=co(x[g],q[g])
   out=dict(fuente=area,modelo=adj,senal=tag,**d)
   if area!='S10':
    a=t[t.name.isin(g)].copy()
    ww=q[g];w=st(ww)/(len(g)-1)
    weights0=w if isinstance(w,pd.Series) else pd.Series(w,index=g)
    weights1=weights0.reindex(a.name).values/a.groupby('name').name.transform('size').values
    assert abs(weights1.sum())<1.e-9
    lo=np.where(weights1>0,a.clo,a.chi)@weights1
    hi=np.where(weights1>0,a.chi,a.clo)@weights1
    div=abs(weights1)@a.dhi
    tl=(max(lo,0.)+min(hi,0.))/div
    out.update(t_cota=tl,p_tope=2*stats.t.sf(abs(tl),a.df.iloc[0]),coef_min=lo,coef_max=hi)
   rows.append(out)
 a=pd.DataFrame(rows);save(a,'sp_pendiente');print(report(a[a.senal.isin(['SP','GVD_AT8'])],'fuente modelo senal genes r rho t_cota p_tope'))
if __name__=='__main__':
 itg();cognition0();rna();bulk()
