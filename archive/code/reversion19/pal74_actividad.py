"""Four-way specificity for within-list word-pair reinstatement. No word labels enter spectral calculations."""
from pal74_matrices import *
def simple(e,i=I,j=J):
 z=e['idx'];d=e['dirs']
 n=len(z);p=len(i)
 bias=0.5
 a=e['c'];b=e['o'];t=e['primera'];o=e['sin_palabra'];r=e['demora']
 def broad(x):return np.broadcast_to(x,(n,p)).ravel()
 return pd.DataFrame(dict(persona=e['persona'],sesion=e['sesion'],copia=e['estado'],estricta=e['estricta'],l=np.repeat(np.arange(n),p),
      a=broad(i),b=broad(j),ia=broad(z[:,i]),ib=broad(z[:,j]),igual_paridad=broad(i%2==j%2),igual_lado=broad(d[:,i]==d[:,j]),
      orden_igual=broad(z[:,i]<z[:,j]),posicion_repetida=broad((z[:,i]==i)|(z[:,j]==j)),algun_ultimo=broad((z[:,i]==5)|(z[:,j]==5)),
      aciertos=broad(a[:,i]&a[:,j]),omitidas=broad(b[:,i]&b[:,j]),una=broad(a[:,i]&b[:,j]),otra=broad(b[:,i]&a[:,j]),
      acierto_1=broad(t[:,i]&t[:,j]),sin_palabra=broad(o[:,i]&o[:,j]),primera_tardia=broad(np.minimum(r[:,i],r[:,j])>=1.2),
      primera_tras=broad(np.minimum(r[:,i],r[:,j])>=2.0),sin_temprana=broad(np.minimum(r[:,i],r[:,j])>=.8),
      primera_muy=broad(np.minimum(r[:,i],r[:,j])>=1.8)))
def name(z,tag,pos):
 return z+'_'+tag+('_pos'if pos else'')
ZONES=['total','ITG','ITG_dos','MTG','STG','hip','fusiforme','temporal','sin_ITG','total_separados','ITG_separados']
SUBZ=['total','ITG']
def score(e,v):
 order=e['idx'];q=simple(e);regs=electrode(e['i'])[2]
 out={}
 for tag in V0:
  t,adj,ok=readout(v,tag)
  for pos,u in [(False,t),(True,adj)]:
   l=np.arange(len(t))[:,None]
   x=u[l,0,order[:,I]];y=u[l,0,order[:,J]]
   a=u[:,1,I];b=u[:,1,J]
   for area in (ZONES if tag=='alta'else SUBZ):
    elig=ok&regs[area]
    code=name(area,tag,pos)
    z,c,d,f,g,n=sim(x,y,a,b,elig,8 if area.startswith('total')else 4)
    out[code]=z.ravel()
    if tag=='alta'and area in SUBZ:
     out[code+'_n']=n.ravel()
     out[code+'_propia']=.5*(c+d).ravel()
     out[code+'_cruzada']=.5*(f+g).ravel()
     # Difference of the two query-specific margins. Shuffle the roles of the two queries as an encoding control.
     out[code+'_exito']=((c-g)-(d-f)).ravel()*.5
     out[code+'_estudio']=((c-f)-(d-g)).ravel()*.5
     out[code+'_signo']=.5*np.sign(z).ravel()
 return pd.concat([q,pd.DataFrame(out)],axis=1)
def analyze(flag=False):
 results=[];n=0
 for who,indices in groups0('todas').items():
  for i in indices:
   if not path(i).exists()and flag:continue
   e=info(i);q=loaded(e)
   r=score(e,q)
   results.append(r);n+=1
   if n%20==0:print('Lectura',n,flush=True)
 x=pd.concat(results,ignore_index=True)
 print('Sesiones, personas, pares antes de los controles',n,x.persona.nunique(),len(x),flush=True)
 assert not x.duplicated(['sesion','l','a','b']).any()
 if not flag:
  assert n==137 and len(x)==3040*15
  local_df(x,'internas')
 return x
def modes(x):
 yield 'unica',x[x.copia!=2]
 yield 'todas',x
 yield 'sin_dos',x[x.copia==0]
 yield 'estricta',x[(x.copia!=2)&x.estricta]
def tally(g,var,inc,sub):
 k=inc&g[var].notna();s=g.loc[k,['persona',var]]
 u=s.groupby('persona')[var].agg(['size','mean'])
 return u[u['size']>=sub]
def pool(x,var,n=5,original='anotada',simple=False):
 a=x.aciertos if original=='anotada'else x.acierto_1
 b=x.omitidas if original=='anotada'else x.sin_palabra
 ax=tally(x,var,a,n);bx=tally(x,var,b,n)
 if not simple:
  for k,idx in [('todo',x.persona.notna()),('aciertos',a),('omisiones',b),('homogeneos',a|b),('mixtos',x.una|x.otra)]:
   v=ax if k=='aciertos'else bx if k=='omisiones'else tally(x,var,idx,n)
   yield k,v['mean'],int(v['size'].sum()),0
 r=ax.join(bx.add_suffix('_b'),how='inner')
 yield 'aciertos_menos_omisiones',r['mean']-r['mean_b'],int(r['size'].sum()),int(r['size_b'].sum())
 if not simple:
  yield 'aciertos_comunes',r['mean'],int(r['size'].sum()),0
  yield 'omisiones_comunes',r['mean_b'],int(r['size_b'].sum()),0
def prepare_primary(x):
 y=x[(x.copia!=2)&x.igual_paridad]
 main=[]
 for region,target in [('total','todo'),('total','aciertos_menos_omisiones'),('ITG','aciertos_menos_omisiones')]:
  k=name(region,'alta',False)
  for code,v,n,m in pool(y,k):
   if code==target:main.append(dict(region=region,contraste=target,pares=n,pares_b=m,**summary_t(v)))
 q=pd.DataFrame(main)
 assert len(q)==3
 if 'p_inversion'in q:q['holm3']=holm(q.p_inversion.fillna(1))
 return q
def perform(x):
 main=prepare_primary(x)
 print(main.T.round(6).to_string(),flush=True)
 rows=[];coverage=[];extra=[];control=[]
 for mode,df in modes(x):
  base=df[df.igual_paridad]
  for area in (ZONES if mode=='unica'else SUBZ):
   k=name(area,'alta',False)
   t=base.loc[base[k].notna()]
   s=t.groupby('persona').agg(pares=('l','size'),bien=('aciertos','sum'),mal=('omitidas','sum'))
   joint=(s.bien>=5)&(s.mal>=5)
   coverage.append(dict(seleccion=mode,region=area,personas=len(s),sesiones=t.sesion.nunique(),pares=len(t),bien=t.aciertos.sum(),omisiones=t.omitidas.sum(),
      suficientes=(s.pares>=5).sum(),aciertos5=(s.bien>=5).sum(),omisiones5=(s.mal>=5).sum(),ambas5=joint.sum(),pares_bien=s.bien[joint].sum(),pares_mal=s.mal[joint].sum(),
      canales_mediana=t[k+'_n'].median()if k+'_n'in t and len(t)else np.nan))
   for tag in (list(V0)if area in SUBZ and mode=='unica'else ['alta']):
    for pos in (False,True):
     k=name(area,tag,pos)
     if not base[k].notna().any():continue
     head=dict(seleccion=mode,region=area,ventana=tag,posicion=pos)
     for label,vec,n,m in pool(base,k):
      test=label in ('todo','aciertos_menos_omisiones')and tag in ('alta','antes')and mode=='unica'
      rows.append(dict(**head,contraste=label,pares=n,pares_b=m,**summary_t(vec,test)))
     if area not in SUBZ or mode!='unica':continue
     if tag in ('alta','temprana','tardia','despues','antes'):
      for cut,b in [('tardia',base[base.primera_tardia]),('dos_s',base[base.primera_tras]),('primera',base)]:
       for label,vec,n,m in pool(b,k,original='primera'if cut=='primera'else'anotada'):
        if label in ('todo','aciertos','aciertos_menos_omisiones','omisiones'):
         extra.append(dict(**head,control=cut,contraste=label,pares=n,pares_b=m,**summary_t(vec,False)))
     if tag!='alta':continue
     for code,b in [('opuesta',df[~df.igual_paridad]),('mismo_lado',base[base.igual_lado]),('lado_opuesto',base[~base.igual_lado]),('sin_ultimo',base[~base.algun_ultimo]),
           ('orden',base[base.orden_igual]),('inverso',base[~base.orden_igual]),('posicion',base[base.posicion_repetida]),('sin_posicion',base[~base.posicion_repetida])]:
      for label,vec,n,m in pool(b,k):
       if label in ('todo','aciertos','omisiones','aciertos_menos_omisiones'):
        extra.append(dict(**head,control=code,contraste=label,pares=n,pares_b=m,**summary_t(vec,False)))
     for v in ('signo','propia','cruzada'):
      for label,vec,n,m in pool(base,k+'_'+v):
       control.append(dict(**head,medida=v,contraste=label,pares=n,pares_b=m,**summary_t(vec,False)))
     for v in ('exito','estudio'):
      b=base[base.una|base.otra].copy()
      b[k+'_'+v]*=np.where(b.una,1,-1)
      t=tally(b,k+'_'+v,b.persona.notna(),5)
      control.append(dict(**head,medida=v,contraste='acierto_frente_omision',pares=int(t['size'].sum()),pares_b=0,**summary_t(t['mean'],False)))
 for t,code in [(main,'principales'),(rows,'misma_sesion'),(coverage,'cobertura'),(extra,'sensibilidades'),(control,'asimetria')]:write(t,code)
def run():
 if '--recuperar'in sys.argv:x=here('internas')
 else:x=analyze('--prueba'in sys.argv)
 if '--prueba'in sys.argv:return
 perform(x)
if __name__=='__main__':run()
