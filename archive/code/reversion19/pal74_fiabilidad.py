"""Session retest, event annotations and permutation invariants. Aggregate summaries only."""
from pal74_actividad import *
from pal74_evaluar import ORDERS
from scipy import stats
def retest(x,region,tag):
 y=x[x.igual_paridad&(x.copia!=2)].copy()
 k=name(region,'alta',tag)
 result=[]
 for who,v in y.groupby('persona'):
  rows=[]
  for s,a in v.groupby('sesion'):
   z={}
   for t,pairs,_,_ in pool(a,k):
    if len(pairs):z[t]=float(pairs.iloc[0])
   if z:rows.append(z)
  if rows:
   df=pd.DataFrame(rows)
   for t in df:
    q=df[t].dropna().to_numpy()
    if len(q)>=2:result.append(dict(persona=who,resultado=t,primera=q[0],segunda=q[1]))
 ans=[]
 if not result:return ans
 for t,table in pd.DataFrame(result).groupby('resultado'):
  v=table.primera.to_numpy();w=table.segunda.to_numpy()
  d=dict(region=region,posicion=tag,resultado=t,personas=len(v),primera=v.mean(),segunda=w.mean(),
     cambio=(w-v).mean(),diferencia_absoluta=np.mean(abs(w-v)),consistencia=np.mean(np.sign(v)==np.sign(w)),positivas=np.sum((v>0)&(w>0)))
  if len(v)>=4 and min(v.std(),w.std())>1.e-11:
   d.update(r=np.corrcoef(v,w)[0,1],rho=stats.spearmanr(v,w).statistic)
   ix=np.random.default_rng(7469876).integers(0,len(v),(9999,len(v)))
   a0,b0=v[ix],w[ix];a=a0-a0.mean(1,keepdims=True);b=b0-b0.mean(1,keepdims=True)
   den=np.sqrt((a*a).sum(1)*(b*b).sum(1))
   use=den>1.e-9
   c=(a*b).sum(1)[use]/den[use]
   if len(c):d.update(li=np.quantile(c,.025),ls=np.quantile(c,.975),replicas=len(c))
  ans.append(d)
 return ans
def voice(e):
 p=rows(filelist()[e['i']]['events'])
 m=defaultdict(list)
 for r in p:
  if r['trial_type']=='REC_EVENT':m[val(r['list']),val(r['probepos'])-1].append(r)
 resp=[]
 for l,z in enumerate(e['z']):
  for j in range(6):
   u=m[z['number'],j]
   a=np.array([float(w['onset'])-z['b'][j]for w in u])
   b=(np.array([val(w['sample'])for w in u])-z['offset'][j+6])/e['hz']
   k=np.array([bool(clean(w['resp_word']))for w in u],bool)
   assert abs(a[k].min(initial=np.inf)-e['demora'][l,j])<1.e-7 if k.any()else not np.isfinite(e['demora'][l,j])
   y=min(a,default=np.inf);q=min(a[k],default=np.inf)
   resp.append(dict(persona=e['persona'],sesion=e['sesion'],l=l,clave=j,marcas=len(a),textos=k.sum(),antes=np.sum(a<0),negativo=np.sum((b<0)&k),
       tarde=np.sum(a>5.5),desfase=np.sum(abs(a-b)>.05),marcas1200=np.sum((a>=0)&(a<1.2)),
       con_marca=len(u)>0,previa=(a<1.2).any(),palabra=(a[k]<1.2).any(),muestra=(b<1.2).any(),omitida=e['o'][l,j],acierto=e['c'][l,j],con_texto=bool(k.any())))
 return pd.DataFrame(resp)
def null(e):
 v=loaded(e);q,ok=sample(v,'alta')
 out=[]
 for l in sorted(set([0,len(q)//2,len(q)-1])):
  for area in ['total','ITG']:
   mask=ok&electrode(e['i'])[2][area]
   z=q[l]
   a,b=I[MATCH],J[MATCH]
   m=z[0,ORDERS[:,a]];n=z[0,ORDERS[:,b]]
   x=np.broadcast_to(z[1,a],m.shape);y=np.broadcast_to(z[1,b],m.shape)
   score=sim(m,n,x,y,mask,8 if area=='total'else 4)[0]
   assert np.all(np.isfinite(score).sum(0)%2==0)
   assert np.max(abs(np.nansum(score,0)))<1.e-12
   out.append(dict(region=area,comparaciones=score.shape[1],permutaciones=score.size,validas=np.isfinite(score).sum(),suma_max=np.max(abs(np.nansum(score,0)))))
 return out
def run():
 x=here('internas')
 s=[]
 for k in ('total','ITG'):
  for center in (True,False):s.extend(retest(x,k,center))
 write(s,'repeticion')
 q=[];a=[]
 for who,indices in groups0().items():
  for i in indices:
   y=info(i);q.append(voice(y));a.extend(null(y))
 b=pd.concat(q,ignore_index=True);n=pd.DataFrame(a)
 r=n.groupby('region',as_index=False).agg(contrastes=('comparaciones','sum'),permutaciones=('permutaciones','sum'),validas=('validas','sum'),suma_max=('suma_max','max'))
 write(r,'nulo_matriz')
 print(r.to_string(index=False),flush=True)
 g=[]
 for label,t in [('todas',b),('correctas',b[b.acierto]),('omitidas',b[b.omitida]),('otras',b[(~b.omitida)&(~b.acierto)])]:
  controls=t.drop(columns=['persona','sesion','l','clave']).sum().astype(int).to_dict()
  g.append(dict(grupo=label,personas=t.persona.nunique(),preguntas=len(t),**controls))
 print(pd.DataFrame(g).to_string(index=False),flush=True)
 write(g,'voz_senal')
 control=[]
 for title,t in [('misma',x[(x.copia!=2)&x.igual_paridad]),('oculta',merge_cross('oculta')),('visible',merge_cross('visible'))]:
  q=t.copy()
  for name1 in ['a','b']:
   u=b[['persona','sesion','l','clave','previa','muestra','con_marca']].rename(columns={'clave':name1,'previa':'previa_'+name1,'muestra':'muestra_'+name1,'con_marca':'marca_'+name1})
   q=q.merge(u,on=['persona','sesion','l',name1],how='left',validate='many_to_one')
   assert not q['previa_'+name1].isna().any()
  masks={'sin_marca_temprana':~q.previa_a&~q.previa_b,'sin_marca_muestra':~q.muestra_a&~q.muestra_b,
   'con_marca_tardia':q.marca_a&q.marca_b&~q.previa_a&~q.previa_b,'centrales':(q.a>0)&(q.b<5)}
  if title=='misma':masks.update(sin_extremos=masks['centrales']&q.ia.between(1,4)&q.ib.between(1,4))
  for k,sub in masks.items():
   for area in ('total','ITG'):
    for result,score,n,m in pool(q[sub],name(area,'alta',False)):
     if result in ('aciertos','omisiones','todo','aciertos_menos_omisiones'):
      control.append(dict(prueba=title,region=area,corte=k,contraste=result,pares=n,pares_b=m,**summary_t(score,False)))
 write(control,'control_voz')
def merge_cross(k):
 from pal74_entre import merge_refs
 y=here('cruces')
 return merge_refs(y[y.tipo==k])
if __name__=='__main__':run()
