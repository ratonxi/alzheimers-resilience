from modelos import *
import networkx as nx
def comparar_msbb():
 t=pd.read_csv(data/'msbb_clinica.csv')
 frame=t[(t.braak>=3)&(t.placas>0)].copy()
 s=frame[['placas','ovillos']].std()
 rows=[];checks=[]
 for edad,cal,same in [(5,.5,False),(5,.25,False),(5,1,False),(10,.5,False),(5,.5,True)]:
  g=nx.Graph()
  for i,j in itertools.combinations(frame.index,2):
   u,v=frame.loc[i],frame.loc[j]
   if u.braak!=v.braak or abs(u.edad-v.edad)>edad or (same and u.mujer!=v.mujer):continue
   dp=abs(u.placas-v.placas)/s.placas;dt=abs(u.ovillos-v.ovillos)/s.ovillos
   if max(dp,dt)>cal:continue
   dist=dp+dt+.2*abs(u.mujer-v.mujer)+.1*abs(u.edad-v.edad)
   g.add_edge(i,j,weight=-round(dist*1e8))
  pairs=sorted([sorted(p) for p in nx.max_weight_matching(g,maxcardinality=True)])
  block=[]
  for j,(u,v) in enumerate(pairs):
   i,k=frame.loc[u],frame.loc[v]
   if i.cdr>k.cdr:i,k=k,i
   block.append(dict(par=j+1,uno=i.id,dos=k.id,edad_a=i.edad,edad_b=k.edad,sexo_igual=i.mujer==k.mujer,braak=i.braak,placas_a=i.placas,placas_b=k.placas,ovillos_a=i.ovillos,ovillos_b=k.ovillos,cdr_a=i.cdr,cdr_b=k.cdr,dif=k.cdr-i.cdr,separacion=int(i.cdr<1 and k.cdr>=1),clara=int(i.cdr==0 and k.cdr>=1)))
  frame2=pd.DataFrame(block)
  if edad==5 and cal==.5 and not same:write(frame2,'parejas_mount')
  rows.append(dict(n=len(frame),edad=edad,caliper=cal,igual_sexo=same,placas_limite=cal*s.placas,ovillos_limite=cal*s.ovillos,pares=len(frame2),dos_puntos=(frame2.dif>=2).sum(),separacion=frame2.separacion.sum(),cero_uno=frame2.clara.sum(),mediana=frame2.dif.median()))
 b=pd.DataFrame(rows);write(b,'mount_sensibilidad');print(b.round(3).to_string(index=False))
def detalle():
 h=pd.read_csv(data/'intervalos.csv').set_index('id').loc[a.id].reset_index()
 c=x.copy();c['meses']=h.meses
 assert c.meses.notna().all()
 ix=list(a.index[a.adnc>=2])
 res=[]
 for age,cal in itertools.product([5,10],[.3,.4,.6,.8]):
  basic=[nx.Graph() for k in range(5)]
  for i,j in itertools.combinations(ix,2):
   u,v=a.iloc[i],a.iloc[j]
   if any(u[k]!=v[k] for k in ['adnc']+est) or abs(u.edad-v.edad)>age:continue
   dq=np.mean(abs(x.loc[i,qcols].to_numpy(float)-x.loc[j,qcols].to_numpy(float)))
   if dq>cal:continue
   basic[0].add_edge(i,j)
   if not (u.late==v.late and u.lewy==v.lewy and abs(u.caa-v.caa)<=1 and abs(u.arteriolas-v.arteriolas)<=1 and (u.microinfartos>0)==(v.microinfartos>0)):continue
   basic[1].add_edge(i,j)
   if not(min(u.anos_visitas,v.anos_visitas)>=5 and abs(u.anos_visitas-v.anos_visitas)<=5):continue
   basic[2].add_edge(i,j)
   if abs(h.total_micro[i]-h.total_micro[j])>1:continue
   basic[3].add_edge(i,j)
   if max(h.meses[i],h.meses[j])<=36:basic[4].add_edge(i,j)
  res.append(dict(edad=age,dist=cal,**{name:len(nx.max_weight_matching(g,maxcardinality=True)) for name,g in zip(['regionales','comorbilidad','seguimiento','numero_micro','cercania'],basic)}))
 grid=pd.DataFrame(res);write(grid,'umbrales');print(grid.to_string(index=False))
 rows=[]
 for t in ['casi','memoria']:
  for label,idx,adj in [('sin_ajuste',c.index,[]),('meses',c.index,['meses']),('meses_visitas',c.index,['meses','visitas','anos_visitas']),('hasta_36',c.index[c.meses<=36],[]),('hasta_24',c.index[c.meses<=24],[])]:
   sub=c.loc[idx];u=np.arange(len(sub));y=sub[t].to_numpy()
   def fit(kk):
    out=[]
    for i in u:
     tr=u[u!=i];X=trainx(sub,kk+adj,tr);out.append(X[i]@ridge(X,tr)@y[tr])
    return np.mean((y-np.array(out))**2)
   base=fit(m1)
   rows.append(dict(resultado=t,version=label,n=len(sub),late3=sum(sub.late==3),otras=1-fit(m2)/base,late=1-fit(m1+['late'])/base))
 ans=pd.DataFrame(rows);print(ans.round(3).to_string(index=False));write(ans,'intervalos')
if __name__=='__main__':comparar_msbb();detalle()
