from datos import *
import networkx as nx
def pairing():
 frame=pop[pop.adnc>=2].copy()
 data=pd.read_csv(d/'parejas_previas.csv')
 x=a.set_index('id')
 def match(u,v,k,kind):
  return dict(origen=kind,par=k,id_a=u.name,id_b=v.name,edad_a=u.edad,edad_b=v.edad,misma_categoria=int((u[['adnc','braak','cerad','thal']]==v[['adnc','braak','cerad','thal']]).all()),lado_igual=int(u.der==v.der) if pd.notna(u.der+v.der) else None,dist=np.mean(np.abs(u[qcols]-v[qcols])),factor_N=np.exp(u.N-v.N),factor_V=np.exp(u.V-v.V),delta_casi=u.casi-v.casi,delta_mem=u.memoria-v.memoria,discordante=int(u.demencia!=v.demencia),dif_micro=abs(u.n_micro-v.n_micro),dif_LATE=abs(u.late-v.late),lewy_igual=int(u.lewy==v.lewy),dif_vascular=max(abs(u.caa-v.caa),abs(u.arteriolas-v.arteriolas)),min_anos=min(u.anos_visitas,v.anos_visitas),dif_anos=abs(u.anos_visitas-v.anos_visitas))
 old=pd.DataFrame([match(x.loc[t.id_a],x.loc[t.id_b],t.par,'original') for t in data.itertuples()])
 print('previas A superior densidad',sum(old.factor_N>1),len(old),'volumen',sum(old.factor_V>1),old.factor_V.count(), 'disponibles ambos',len(old.dropna()))
 for t in ['factor_N','factor_V']:
  q=old[t].dropna()
  print(t,stats.binomtest(sum(q>1),len(q)).pvalue,'0',sum(q==1))
 write(old,'previas')
 panels=[];allp=[]
 # Similarity defined by a symmetric multiplicative tolerance: larger / smaller.
 eligible=[]
 for i,j in itertools.combinations(frame.id,2):
  u=x.loc[i];v=x.loc[j]
  if abs(u.edad-v.edad)>10 or any(u[k]!=v[k] for k in ['adnc','braak','thal','cerad']):continue
  eligible.append((i,j,u,v,match(u,v,0,'inicial')))
 for r in [1.1,1.2,1.3,1.5]:
  for label in ['estadios','regiones','ambos','lado','otras','seguimiento']:
   g=nx.Graph()
   for i,j,u,v,dif in eligible:
    if not dif['misma_categoria'] or abs(u.edad-v.edad)>10:continue
    if label!='estadios' and dif['dist']>.4:continue
    if label not in ['estadios','regiones'] and max(abs(u.N-v.N),abs(u.V-v.V))>np.log(r):continue
    if label=='lado' and not dif['lado_igual']:continue
    if label in ['otras','seguimiento'] and (dif['dif_micro']>1 or dif['dif_LATE']!=0 or not dif['lewy_igual'] or dif['dif_vascular']>1):continue
    if label=='seguimiento' and (dif['min_anos']<5 or dif['dif_anos']>5 or max(u.meses,v.meses)>36):continue
    cost=dif['dist']*2+abs(u.edad-v.edad)/10+abs(u.estudios-v.estudios)/8+.35*abs(u.mujer-v.mujer)+.25*abs(u.der-v.der)+abs(u.N-v.N)+abs(u.V-v.V)
    g.add_edge(i,j,weight=-round(cost*1e8))
   pairs=sorted([sorted(p) for p in nx.max_weight_matching(g,maxcardinality=True)])
   rows=[]
   for n,(i,j) in enumerate(pairs):
    u,v=x.loc[i],x.loc[j]
    if v.casi>u.casi:u,v=v,u
    rows.append(dict(tolerancia=r,**match(u,v,n+1,label)))
   allp+=rows
   panels.append(dict(tolerancia=r,criterio=label,combinaciones=len(g.edges),n=len(rows),discordantes=sum(q['discordante'] for q in rows),mediana=np.median([q['delta_casi'] for q in rows]) if rows else np.nan))
 m=pd.DataFrame(panels);p=pd.DataFrame(allp)
 write(p,'emparejamientos');write(m,'umbrales')
 print(m.pivot(index='criterio',columns='tolerancia',values='n').to_string())
 print(p[(p.tolerancia==1.2)&(p.origen=='ambos')].round(3).to_string(index=False))
if __name__=='__main__':pairing()
