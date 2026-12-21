from parejas import *
def limites():
 # These are descriptive requirements, chosen in a second phase after seeing the primary results.
 # No outcome is used to form or optimize these matches.
 req=['estadios','edad_5','areas_04','late','lewy','vasos','seguimiento']
 ix=list(a.index[a.adnc>=2])
 rows=[]
 for i,j in itertools.combinations(ix,2):
  ai=a.iloc[i];aj=a.iloc[j]
  if any(ai[k]!=aj[k] for k in ['adnc']+est):continue
  dist=np.mean(abs(x.loc[i,qcols].to_numpy(float)-x.loc[j,qcols].to_numpy(float)))
  age=abs(ai.edad-aj.edad)
  dw=age/10+abs(ai.estudios-aj.estudios)/8+.35*abs(ai.mujer-aj.mujer)+2*dist
  # For the first level keep the same 10-year cap as the main comparison.
  ok=[age<=10,age<=5,dist<=.4,ai.late==aj.late,ai.lewy==aj.lewy,abs(ai.caa-aj.caa)<=1 and abs(ai.arteriolas-aj.arteriolas)<=1 and (ai.microinfartos>0)==(aj.microinfartos>0),min(ai.anos_visitas,aj.anos_visitas)>=5 and abs(ai.anos_visitas-aj.anos_visitas)<=5]
  rows.append((i,j,ok,dw))
 panel=[];matches=[]
 for k,name in enumerate(req):
  for mode in ['sucesivo','solo']:
   g=nx.Graph()
   for i,j,f,dist in rows:
    if (all(f[:k+1]) if mode=='sucesivo' else (f[0] and f[k])):
     g.add_edge(i,j,weight=-round(dist*1e8))
   pairs=sorted([sorted(p) for p in nx.max_weight_matching(g,maxcardinality=True)])
   for i,j in pairs:
    matches.append(dict(tipo=mode,criterio=name,uno=a.id[i],dos=a.id[j],distancia_casi=abs(a.casi[i]-a.casi[j]),discordante=int(a.demencia[i]!=a.demencia[j])))
   panel.append(dict(tipo=mode,criterio=name,n_donantes=len(g.nodes),combinaciones=len(g.edges),pares=len(pairs),discordantes=sum(a.demencia[i]!=a.demencia[j] for i,j in pairs),mediana=np.median([abs(a.casi[i]-a.casi[j]) for i,j in pairs]) if pairs else np.nan))
 r=pd.DataFrame(panel);print(r.round(3).to_string(index=False))
 write(r,'limites');write(pd.DataFrame(matches),'limites_pares')
def strata():
 pr=tabla('predicciones').set_index('id').loc[a.id].reset_index()
 rows=[]
 for res in ['casi','memoria']:
  e1=(pr[res]-pr[res+'_areas'])**2;e2=(pr[res]-pr[res+'_otras'])**2
  for k,sub in [('todos',a.index),('sin_late3',a.index[a.late<3]),('late3',a.index[a.late==3])]:
   rows.append(dict(resultado=res,subgrupo=k,n=len(sub),mse1=e1[sub].mean(),mse2=e2[sub].mean(),mejora=1-e2[sub].sum()/e1[sub].sum(),fraccion_reduccion=(e1[sub]-e2[sub]).sum()/(e1-e2).sum()))
 b=pd.DataFrame(rows);write(b,'reparto_error');print(b.round(4).to_string(index=False))
if __name__=='__main__':limites();strata()
