"""Independent animals. Quantify geometry, possible links, conflicts, removal and shifted controls."""
from c74_umbral import *
from c74_pruebas import fit
def data():
 a=private_read('geometria')
 aa=[]
 for m,g,ids in groups('EOF'):
  for i in [0,1]:
   tp=str(123+111*i)
   b=a[(a.animal==m['animal'])&(a.terna==tp)].copy()
   u,v=b.extremo0,b.extremo1
   assert np.array_equal(g[i]['gid'][u],b.clave) and np.array_equal(g[i+2]['gid'][v],b.clave)
   z=g[i+1];x=b.j.to_numpy();ix=b.medio.to_numpy();p=g[3*(1-i)]
   g4=np.unique(p['gid'][p['accepted']])
   b['cuarto']=np.isin(z['gid'][x],g4)
   b['clave_cuarto']=np.isin(b.clave,g4)
   b['sin_aceptada']=z['accepted'][b.sin_j]
   b['n0']=counts(g[i],5,575)[u];b['n1']=counts(g[i+2],5,575)[v]
   b['con_eventos']=(b.n0>0)&(b.n1>0)
   b['nmedio']=np.where((ix>=0)&z['has'][ix],counts(z,5,575)[ix],np.nan)
   b['npropuesto']=np.where(z['has'][x],counts(z,5,575)[x],np.nan)
   b['estado']=np.select([~b.referencia_aceptada,b.enlace0|b.enlace1,b.cuarto],
         ['rechazada','conflicto','solo_cuarto'],default='libre')
   assert ((~b.referencia_aceptada)==(b.estado=='rechazada')).all()
   assert np.all(z['gid'][ix[ix>=0]]==b.clave[ix>=0])
   aa.append(b)
 h=pd.concat(aa,ignore_index=True)
 assert not h.duplicated(['animal','terna','clave']).any()
 assert not h[~h.conocida].duplicated(['animal','clave']).any()
 return h
def slices(a):
 for label,valid in [('todas',np.ones(len(a),bool)),('con_eventos',a.con_eventos)]:
  for uso in ['calibrar','probar','ambos']:
   for tr in ['123','234','ambas']:
    x=a[valid&((a.uso==uso)|(uso=='ambos'))&((a.terna==tr)|(tr=='ambas'))]
    yield dict(extremos=label,uso=uso,terna=tr),x
def calc(h,p):
 ok=hit(h,p)&h.reciproco.to_numpy()
 assert not h[ok].duplicated(['animal','terna','j']).any()
 return h.assign(pasa=ok,alternativa=hit(h,p,'sin_'))
def geom(a):
 rows=[]
 for q,x in slices(a):
  if q['extremos']!='todas':continue
  t=x[x.conocida]
  for k in ['traslacion','afin','local','forma_real','desacuerdo','anclas0','anclas1','radio0','radio1']:
   v=t[k]
   rows.append(dict(**q,medida=k,n=len(v),minimo=v.min(),media=v.mean(),mediana=v.median(),p90=v.quantile(.9),p95=v.quantile(.95),maximo=v.max()))
 out(pd.DataFrame(rows),'precision')
def run():
 a=data();b=private_read('desplazada')
 p=first(calibrate(a))
 assert p==(3,.85,0.)
 geom(a);v=[];miss=[];ctrl=[];rates=[]
 base=['animal','terna','clave']
 c=b.merge(a[base+['uso','con_eventos','conocida']],on=base,validate='many_to_one')
 assert len(c)==len(a)*8
 for mode,par in [('principal',p),('estricto',(2,.90,.10))]:
  t=calc(a,par);d=c.assign(pasa=hit(c,par)&c.dentro)
  if mode=='principal':private(t,'enlace_geo')
  for tag,x in slices(t):
   g=dict(criterio=mode,**tag)
   u=x[x.conocida];y=x[~x.conocida]
   e=evaluate(u,par)
   v.append(dict(**g,**e,total=len(x),sin_columna=u.nmedio.isna().sum(),ceros=sum(u.nmedio==0),
       falsa_rechazada=sum(u.alternativa&~u.sin_aceptada),errores_rechazada=sum(u.pasa&~u.coincide&~u.referencia_aceptada)))
   z=y[y.pasa]
   counts0={k:sum(z.estado==k)for k in ['rechazada','conflicto','solo_cuarto','libre']}
   assert sum(counts0.values())==len(z)
   miss.append(dict(**g,total=len(x),ratones=y.animal.nunique(),ausentes=len(y),coincidencias=len(z),
        ratones_con_coincidencias=z.animal.nunique(),**counts0,con_columna=z.npropuesto.notna().sum(),con_eventos=sum(z.npropuesto>0),
        sin_conflicto=sum(z.estado.isin(['rechazada','libre'])),sin_competencia=sum(z.estado!='conflicto'),sin_candidata=len(y)-len(z)))
   for label,selector in [('todas',y.pasa),('rechazadas',y.pasa&(y.estado=='rechazada')),
       ('sin_conflicto',y.pasa&y.estado.isin(['rechazada','libre'])),('sin_competencia',y.pasa&(y.estado!='conflicto')),
       ('al_retirar',u.alternativa),('conocida',u.pasa&u.coincide),('erronea',u.pasa&~u.coincide)]:
    w=selector.groupby(x.animal).mean()
    rates.append(dict(**g,categoria=label,n=len(selector),aceptadas=selector.sum(),**fit(w)))
  for tag,x in slices(d):
   for state,y in x.groupby('conocida'):
    r=y[y.dentro];z=r[r.pasa]
    ctrl.append(dict(criterio=mode,**tag,conocida=state,total=len(y),dentro=len(r),fuera=len(y)-len(r),aceptadas=len(z),
           rechazada=sum(~z.aceptada),tasa=len(z)/len(r),tasa_rechazada=sum(~z.aceptada)/len(r)))
 for k,w in [('referencia',v),('ausentes',miss),('giro',ctrl),('tasas',rates)]:
  table=pd.DataFrame(w);out(table,'geometria_'+k)
  if k!='tasas':print(k,table.query("criterio=='principal'and ((extremos=='con_eventos'and uso=='ambos'and terna!='ambas')or(extremos=='todas'and uso=='probar'and terna=='ambas'))").round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
