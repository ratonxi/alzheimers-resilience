from datos import *
import networkx as nx
def match(maxage=10,loss=1,caliper=None):
 ix=list(a.index[a.adnc>=2])
 g=nx.Graph()
 for i,j in itertools.combinations(ix,2):
  ai=a.iloc[i];aj=a.iloc[j]
  if any(ai[k]!=aj[k] for k in ['adnc']+est):continue
  if abs(ai.edad-aj.edad)>maxage:continue
  # distance uses log1p(percentage area) in each of four regions for AT8 and 6E10
  delta=x.loc[i,qcols].to_numpy(float)-x.loc[j,qcols].to_numpy(float)
  dquant=np.mean(abs(delta))
  if caliper is not None and dquant>caliper:continue
  d=abs(ai.edad-aj.edad)/10+abs(ai.estudios-aj.estudios)/8+.35*abs(ai.mujer-aj.mujer)+loss*2*dquant
  g.add_edge(i,j,weight=-round(d*1e8))
 pairs=sorted([sorted(p) for p in nx.max_weight_matching(g,maxcardinality=True)])
 out=[]
 for k,(i,j) in enumerate(pairs):
  u,v=a.iloc[i],a.iloc[j]
  if u.casi<v.casi:u,v=v,u
  delta=x.loc[i,qcols].to_numpy(float)-x.loc[j,qcols].to_numpy(float)
  rec=dict(par=k+1,adnc=u.adnc,braak=u.braak,thal=u.thal,cerad=u.cerad,distancia=np.mean(abs(delta)),edad_dif=abs(u.edad-v.edad),misma_educacion=u.estudios==v.estudios,mismo_sexo=u.mujer==v.mujer,distancia_casi=u.casi-v.casi,dif_memoria=u.memoria-v.memoria,discordante=int(u.demencia!=v.demencia))
  for suf,person in [('a',u),('b',v)]:
   for c in ['id','edad','visitas','anos_visitas','estudios','mujer','casi','memoria','demencia','media_tau','media_ab',*qcols,*cop,*histo]:
    rec[c+'_'+suf]=person[c]
  out.append(rec)
 return pd.DataFrame(out)
def resumen(p):
 return dict(pares=len(p),discordantes=p.discordante.sum(),mediana_edad=p.edad_dif.median(),mediana_distancia=p.distancia.median(),mediana_casi=p.distancia_casi.median(),mediana_DE=p.distancia_casi.median()/a.casi.std(),dif_una_DE=(p.distancia_casi>=a.casi.std()).sum(),misma_dir_memoria=(p.dif_memoria>0).sum(),max_casi=p.distancia_casi.max())
def save():
 t=match();write(t,'parejas')
 assert not pd.concat([t.id_a,t.id_b]).duplicated().any()
 checks=[('principal',t),('edad_5',match(5)),('sin_areas',match(loss=0)),('dist_04',match(caliper=.4)),('dist_06',match(caliper=.6))]
 r=pd.DataFrame([dict(version=et,**resumen(p)) for et,p in checks if len(p)])
 print(r.round(3).to_string(index=False))
 write(r,'parejas_resumen')
 print(t[['par','braak','thal','cerad','edad_dif','distancia','casi_a','casi_b','media_tau_a','media_tau_b','discordante']].round(3).sort_values('distancia').head(9).to_string(index=False))
 nt=z.groupby(['adnc','demencia']).size().unstack().fillna(0).astype(int).reset_index()
 nt.columns=['adnc','sin_demencia','con_demencia'];write(nt,'recuento')
if __name__=='__main__':save()
