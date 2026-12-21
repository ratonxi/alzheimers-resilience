"""Independent check of the order of six blocks using locomotion duration, without using any change in bursting."""
from tau73_frecuencia import *
def verify_locomotion(cc):
 rows=[];tests=[];answers={}
 for stage,fn,tag,idx in [('WT','S2','S2I_left',0),('antes','S7','S7G_left',0),('tras','S7','S7G_left',1)]:
  target=600*c(fn,tag,idx)
  if stage=='antes':
   p=c('S2','S2I_left',1)
   assert np.max(abs(p-target/600))<1.e-6
  orders=[]
  for ix in itertools.permutations(range(6)):
   distance=[];chosen=[]
   for j,i in enumerate(ix):
    a=cc[stage][i];best=min(a,key=lambda z:abs(z[1]-target[j]))
    distance.append(abs(best[1]-target[j]));chosen.append(best)
   orders.append((max(distance),sum(distance),ix,chosen))
  orders.sort();mx,sm,prm,picks=orders[0]
  best=np.roll(np.arange(6),int(stage!='WT'))
  assert tuple(best)==prm
  tests.append(dict(etapa=stage,permutaciones=len(orders),orden=','.join(str(g+1)for g in prm),max_error=mx,error_absoluto_medio=sm/6,
   siguiente_max=orders[1][0],otra_suma=min(t[1] for t in orders[1:]),ajustes_hasta2=sum(t[0]<=2 for t in orders),
   ajustes_hasta4=sum(t[0]<=4 for t in orders),ajustes_hasta6=sum(t[0]<=6 for t in orders),
   duracion_minima=all(d[1]==min(b for a,b in cc[stage][i])for i,d in zip(prm,picks,strict=True))))
  answers[stage]=[]
  for j,i in enumerate(prm):
   ra,mb=picks[j]
   allowed=[p for p in cc[stage][i]if abs(p[1]-target[j])<=2]
   answers[stage].append((i,ra,mb))
   rows.append(dict(etapa=stage,fila=j+1,orden_tasas=i+1,mov_publicado=target[j],mov_mejor=mb,distancia=abs(target[j]-mb),
                 opciones_2s=len(allowed),reposo_compatible=joined(set(z[0]for z in allowed)),reposo_minimo=ra,resto=600-ra-mb))
 out(rows,'elli_locomocion');out(tests,'elli_locomocion_orden')
 print(pd.DataFrame(tests).to_string(index=False),flush=True)
 return answers
def main():
 d=freq(True);cc=clocks(run_dur(d))
 verify_locomotion(cc)
if __name__=='__main__':main()
