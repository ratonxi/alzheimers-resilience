from evolucion import *
from itertools import combinations
def matching():
 # Descriptivo y posterior. Elegir parejas sin consultar ni la AUC ni la memoria de seguimiento.
 a=sample();d=a[a.grupo==1].set_index('id')
 rows=[]
 for x,y in combinations(d.index,2):
  u=d.loc[x];v=d.loc[y]
  vals=np.abs([u.edad-v.edad,u.mem2-v.mem2,u.amiloide-v.amiloide,2*(u.hip-v.hip)/(u.hip+v.hip),u.intervalo-v.intervalo])
  ratios=vals/np.array([5,.35,.05,.10,1.0])
  r=dict(a=x,b=y,edad=vals[0],mem=vals[1],amiloide=vals[2],hip=vals[3],intervalo=vals[4],maximo=max(ratios),distancia=np.linalg.norm(ratios),
      sexo=int(u.mujer==v.mujer),tau=abs(u.tau-v.tau))
  rows.append(r)
 frame=pd.DataFrame(rows).sort_values(['distancia','a','b'])
 keep=[];summary=[]
 for margin in [.75,1,1.25,1.5,2]:
  for sex in [False,True]:
   for req in [False,True]:
    hit=frame[frame.maximo<=margin]
    if sex:hit=hit[hit.sexo==1]
    if req:hit=hit[hit.tau<=.05*margin]
    used=set();nr=0;ok=0;diff=[]
    for r in hit.itertuples():
     if r.a in used or r.b in used:continue
     used.update([r.a,r.b]);nr+=1
     U=d.loc[r.a];V=d.loc[r.b]
     dm=U.mem3-V.mem3;dc=U.cambio-V.cambio;da=U.auc-V.auc
     diff.append(abs(dm));ok+=int(dc*da>0)
     keep.append(dict(margen=margin,sexo=int(sex),exige_tau=int(req),a=r.a,b=r.b,distancia=r.distancia,
                      diferencia_memoria=dm,diferencia_cambio=dc,diferencia_auc=da))
    summary.append(dict(margen=margin,sexo=int(sex),exige_tau=int(req),posibles=len(hit),parejas=nr,concordantes=ok,mediana_dif=np.median(diff) if nr else np.nan))
 write(keep,'parejas');write(summary,'resumen_parejas')
 print(pd.DataFrame(summary).query('margen==1').to_string(index=False))
if __name__=='__main__':matching()
