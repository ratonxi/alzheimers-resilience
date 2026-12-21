"""Prior partner intrusion and contemporaneous comparisons. Person is the unit of inference."""
from pal74_duplicada import *
from pal74_doble import compute
def annotate(t,reverse=False,voice='anotada'):
 m=prepare(t,reverse,voice)
 b=m[m['cambio'].notna()].copy()
 for name in ('anterior_lista','anterior_sesion','reaparece_meta','era_pista','previa_correcta','mismo_lado','cambio'):
  b[name]=b[name].astype(bool)
 b['antigua']=b.voz==b.vieja
 assert np.all(b.acierto[~b.cambio]==b.antigua[~b.cambio])
 assert (b.groupby(['persona','sesion','pista']).size()<2).all()
 loc={(u.sesion,w):(u.lista,u.pista==w)for u in m.itertuples()for w in (u.pista,u.meta)}
 b['de_nuevo']=[loc.get((u.sesion,u.vieja),(np.nan,False))[0]for u in b.itertuples()]
 b['hoy_pista']=[loc.get((u.sesion,u.vieja),(np.nan,False))[1]for u in b.itertuples()]
 assert np.array_equal(b['de_nuevo'].notna(),b.anterior_sesion)
 b['antes_en_sesion']=b.de_nuevo<b.lista
 b['despues_en_sesion']=b.de_nuevo>b.lista
 assert np.array_equal(b.de_nuevo==b.lista,b.anterior_lista)
 b['misma_unidad']=b.lista==b.anterior_lista_num
 b['misma_pregunta']=b.pregunta==b.antes_preg
 b['de_nuevo_fuera']=~b.anterior_sesion
 return b
def candidates(b):
 pieces=[]
 for s,r in b[b.cambio].groupby('sesion'):
  q=r.copy()
  k=q.vieja.to_numpy()[None,:]
  v=q.voz.to_numpy()[:,None]
  allowed=(k!=k.T)&(k!=q.pista.to_numpy()[:,None])&(k!=q.meta.to_numpy()[:,None])
  assert np.diag(allowed).sum()==0
  same=(v==k)&allowed
  # Each of n-1 shifts supplies exactly one alternative per row. Exclude an alternative if it is today's cue or target or the actual former partner.
  for code,mask in [('nulo',allowed),('nulo_lugar',allowed&(q.anterior_lista.to_numpy()[:,None]==(q.de_nuevo.to_numpy()[None,:]==q.lista.to_numpy()[:,None]))&
       (q.anterior_sesion.to_numpy()[:,None]==q.anterior_sesion.to_numpy()[None,:])&
       (q.antes_en_sesion.to_numpy()[:,None]==(q.de_nuevo.to_numpy()[None,:]<q.lista.to_numpy()[:,None])))]:
   q[code]=(same&mask).sum(1)/np.where(mask.sum(1)>0,mask.sum(1),np.nan)
  q['opciones']=allowed.sum(1)
  pieces.append(q)
 return pd.concat(pieces,ignore_index=True)
def terms(t):
 for col in ('era_pista','previa_correcta','anterior_lista','anterior_sesion','hoy_pista','antes_en_sesion','despues_en_sesion','reaparece_meta'):
  for flag in (True,False):yield col+'_'+str(int(flag)),t[t[col]==flag]
 yield 'errores_con_palabra',t[t.emision&~t.acierto]
 yield 'sin_repetir_en_lista',t[~t.anterior_lista]
 yield 'anterior_acertada_pista',t[t.era_pista&t.previa_correcta]
 yield 'anterior_acertada_respuesta',t[(~t.era_pista)&t.previa_correcta]
 yield 'consecutivas_nominales',t[t.distancia==1]
def intrusions(t,nmin,code,expand):
 z=t.dropna(subset=[code]).copy()
 q=[('todas',z)]+(list(terms(z))if expand else [])
 result=[]
 for cut,g in q:
  v=g.groupby('persona').agg(n=('acierto','size'),x=('antigua','sum'),y=(code,'sum'),a=('acierto','sum'),o=('omision','sum'))
  v=v[v.n>=nmin];e=v.x/v.n;u=v.y/v.n
  result.append(dict(tipo_trabajo='intrusion',umbral=nmin,metodo=code,corte=cut,n=v.n.sum(),efectos=v.x.sum(),esperado=v.y.sum(),
     aciertos=v.a.sum(),omisiones=v.o.sum(),observado_medio=e.mean(),esperado_medio=u.mean(),**summary(e-u)))
 return result
def advantages(b,nmin):
 arr=[]
 for name,w in [('total',b),('sin_lista_igual',b[~b.repite_lista])]:
  cols=['persona','sesion','cambio']
  v=w.groupby(cols).agg(n=('acierto','size'),x=('acierto','sum')).unstack()
  if len(v)==0 or not {True,False}.issubset(v.n.columns):continue
  v=v.dropna()
  n=np.minimum(v.n[False],v.n[True])
  p=pd.DataFrame(dict(suma=n,n0=v.n[False],n1=v.n[True],x0=v.x[False],x1=v.x[True],rep=n*v.x[False]/v.n[False],cam=n*v.x[True]/v.n[True]))
  a=p.groupby('persona').sum();a=a[(a.n0>=nmin)&(a.n1>=nmin)]
  est=a.rep/a.suma;control=a.cam/a.suma
  arr.append(dict(tipo_trabajo='repeticion',umbral=nmin,metodo='intra_sesion',corte=name,n=a.suma.sum(),repeticiones=a.n0.sum(),cambios=a.n1.sum(),
      efectos=a.x0.sum(),aciertos_cambio=a.x1.sum(),observado_medio=est.mean(),esperado_medio=control.mean(),**summary(est-control)))
 return arr
def overall(b):
 results=[]
 for flag in [True,False]:
  s=b[b.cambio==flag]
  for name,z in [('todas',s),('en_lista_repetida',s[s.repite_lista]),('lista_distinta',s[~s.repite_lista])]:
   if not len(z):continue
   v=z.groupby('persona').acierto.mean()
   results.append(dict(cambio=flag,corte=name,consultas=len(z),sesiones=z.sesion.nunique(),aciertos=z.acierto.sum(),omisiones=z.omision.sum(),
     previa_correcta=z.previa_correcta.sum(),antes_pista=z.era_pista.sum(),misma_lista=z.misma_unidad.sum(),mismo_puesto=z.misma_pregunta.sum(),
     antigua=z.antigua.sum(),**summary(v,None)))
 return results
def allwork():
 raw=parse(False)
 variants=[]
 for mode in ('unica','todas','sin_dos'):
  w=filter0(raw,mode)
  c=0;z=0;d=0;j=0
  for x in dataset(w,K):
   m=(np.array(choices(x,'anotada'))[:,None]==np.array(x['targets'])[None,:]).astype(int)
   v=compute(m);c+=v['dos'];z+=v['opciones'];d+=v['maximo'];j+=v['pares']
  variants.append(dict(tratamiento=mode,pares=j,dos=c,opciones=z,techo=d,nulo=z/6))
 ans=[];gross=[]
 for mode,voice,rev in [('unica','anotada',False),('unica','primera',False),('unica','anotada',True),
         ('todas','anotada',False),('sin_dos','anotada',False)]:
  print('Comparando',mode,voice,rev,flush=True)
  b=annotate(filter0(raw,mode),rev,voice)
  key=dict(tratamiento=mode,voz=voice,inversa=rev)
  gross.extend(dict(**key,**x)for x in overall(b))
  y=candidates(b)
  for nmin in (1,10):
   q=intrusions(y,nmin,'nulo',True)+intrusions(y,nmin,'nulo_lugar',False)+advantages(b,nmin)
   ans.extend(dict(**key,**x)for x in q)
  if mode=='unica'and not rev and voice=='anotada':
   y.drop(columns=['voz','pista','meta','vieja']).to_parquet(C/'cambio.parquet',index=False)
 a=pd.DataFrame(ans);b=pd.DataFrame(gross)
 sel=(a.tratamiento=='unica')&(~a.inversa)&(a.voz=='anotada')&(a.umbral==10)&(a.metodo.isin(['nulo','intra_sesion']))&(a.corte.isin(['todas','total']))
 assert sel.sum()==2
 a.loc[sel,'holm2']=holm(a.loc[sel,'p_signos'].fillna(1))
 for tab,code in [(a,'interferencia'),(b,'exposicion'),(variants,'recuerdo_control')]:write(tab,code)
 print(a[a.corte.isin(['todas','total'])&(a.metodo!='nulo_lugar')&(a.tratamiento=='unica')][['voz','inversa','tipo_trabajo','umbral','n','efectos','esperado','personas','media','li','ls','superan','inferiores','p_signos','holm2']].round(6).to_string(index=False),flush=True)
 print(b.query("tratamiento=='unica' and not inversa and voz=='anotada'")[['cambio','corte','consultas','sesiones','personas','aciertos','antigua','media']].to_string(index=False),flush=True)
 print(variants,flush=True)
if __name__=='__main__':allwork()
