"""Across-session control: hidden answer versus visible cue in an unrelated encoding pair."""
from pal74_actividad import *
TAGS=['alta','antes','temprana','tardia','despues']
def matchchannels(i,j):
 a,A,ga=electrode(i);b,B,gb=electrode(j)
 lookup={q:k for k,q in enumerate(b)}
 x=np.array([k for k,q in enumerate(a)if q in lookup],int)
 y=np.array([lookup[a[k]]for k in x],int)
 exact=np.all(A[x]==B[y],1)
 known=(~np.isin(A[x],['','n/a'])).all(1)&(~np.isin(B[y],['','n/a'])).all(1)
 itg=ga['ITG'][x]&gb['ITG'][y]
 eligibility=dict(n=len(x),nc0=len(a),nc1=len(b),fraccion=len(x)/min(len(a),len(b)),iguales=a==b,nombres=set(a)==set(b),
    regio=exact.sum(),conocidos=known.sum(),regio_bien=(exact&known).sum(),ITG=itg.sum())
 return (x,y,exact&known,itg),eligibility
def prepare_cross(e,f):
 u=e['i'];v=f['i']
 assert u!=v and e['persona']==f['persona']and e['sesion']!=f['sesion']
 alignment,quality=matchchannels(u,v)
 head=dict(persona=e['persona'],sesion=e['sesion'],referencia=f['sesion'],pasada=f['sesion']<e['sesion'],
   estricta=e['estricta']and f['estricta'],**quality)
 if quality['n']<8 or quality['fraccion']<.8:return None,head,alignment
 positions={}
 for a,z in enumerate(f['z']):
  inv=np.argsort(z['idx'])
  for b,pair in enumerate(z['pairs']):
   j=inv[b]
   for s,w in enumerate(pair):
    assert w not in positions
    positions[w]=(a,b,s,j,z['words'][j]==w,z['targets'][j]==w,set(pair))
 refs=[]
 for g,z in enumerate(e['z']):
  cues=z['words'];goals=z['targets'];resp=choices(z,'anotada')
  for j,k in zip(I[MATCH],J[MATCH]):
   if j>=k:raise ValueError()
   study={cues[j],cues[k],goals[j],goals[k]}
   assert len(study)==4
   for mode,wordset in [('visible',cues),('oculta',goals),('erronea',resp)]:
    w1,w2=wordset[j],wordset[k]
    if w1==w2 or w1 not in positions or w2 not in positions:continue
    if mode=='erronea'and (w1 in study or w2 in study):continue
    p=positions[w1];q=positions[w2]
    allwords=study|{w1,w2}
    if p[-1]&allwords!={w1} or q[-1]&allwords!={w2}:continue
    assert (p[0],p[1])!=(q[0],q[1])
    refs.append(dict(l=g,a=j,b=k,tipo=mode,ref1=p[0],ref2=q[0],a1=p[1],a2=q[1],j1=p[3],j2=q[3],
      cara=p[2]==q[2],paridad=p[1]%2==q[1]%2,misma_ref=p[0]==q[0],eran_pistas=p[4]and q[4],eran_objetivos=p[5]and q[5]))
 if not refs:return None,head,alignment
 y=pd.DataFrame(refs)
 t=simple(e,I[MATCH],J[MATCH])
 r=y.merge(t,on=['l','a','b'],how='left',validate='many_to_one')
 assert len(r)==len(y)and r.persona.eq(e['persona']).all()and r.igual_paridad.all()
 r['referencia']=f['sesion'];r['pasada']=head['pasada'];r['estricta']=head['estricta']
 r['identica']=head['iguales'];r['coincide']=head['nombres']
 return r,head,alignment
def data(e):
 q=loaded(e)
 return {k:readout(q,k)for k in TAGS}
def runpair(e,f,t,a,feature0,feature1):
 x,y,agreed,itg=a
 l=t.l.to_numpy();j=t.a.to_numpy();k=t.b.to_numpy()
 r1=t.ref1.to_numpy();r2=t.ref2.to_numpy()
 vals={}
 for tag in TAGS:
  X,Y=feature0[tag],feature1[tag]
  elig=X[2][x]&Y[2][y]
  for pos in (False,True):
   u=X[int(pos)];v=Y[int(pos)]
   p=u[l,1,j][:,x];q=u[l,1,k][:,x]
   m=v[r1,0,t.a1.to_numpy()][:,y];n=v[r2,0,t.a2.to_numpy()][:,y]
   for reg in (['total','ITG','coincidente']if tag=='alta'else ['total']):
    use=elig if reg=='total'else (elig&itg if reg=='ITG'else elig&agreed)
    d,aa,bb,cc,dd,nn=sim(m,n,p,q,use,4 if reg=='ITG'else 8)
    id0=name(reg,tag,pos);vals[id0]=d
    if tag=='alta'and reg=='total':
     vals[id0+'_signo']=.5*np.sign(d);vals[id0+'_n']=nn
     vals[id0+'_ajuste']=((aa-dd)-(bb-cc))*.5
     use2=t.eran_pistas.to_numpy()
     # The word of interest was visible at a different TEST_PROBE.
     m2=v[r1,1,t.j1.to_numpy()][:,y];n2=v[r2,1,t.j2.to_numpy()][:,y]
     v2=sim(m2,n2,p,q,use,8)[0];vals[id0+'_preg']=np.where(use2,v2,np.nan)
 return pd.concat([t,pd.DataFrame(vals)],axis=1)
def analyze(partial=False,selection=False):
 recs=[];support=[]
 for who,indices in groups0().items():
  if partial:indices=[i for i in indices if path(i).exists()]
  if len(indices)<2:continue
  records=[info(i)for i in indices];features={}
  for e,f in itertools.permutations(records,2):
   t,head,a=prepare_cross(e,f)
   support.append(head)
   if t is None:continue
   if selection:recs.append(t);continue
   i,j=e['i'],f['i']
   for u in (e,f):
    if u['i']not in features:features[u['i']]=data(u)
   recs.append(runpair(e,f,t,a,features[i],features[j]))
  if not selection:print('Pares de sesiones con datos',len(recs),flush=True)
 x=pd.concat(recs,ignore_index=True);s=pd.DataFrame(support)
 if not partial and not selection:
  local_df(x,'cruces');local_df(s,'montajes')
 assert not x.duplicated(['persona','sesion','referencia','l','a','b','tipo']).any()
 print('Personas por modalidad y datos',x.groupby('tipo').agg(personas=('persona','nunique'),registros=('sesion','size')).to_string(),flush=True)
 return x,s
KEY=['persona','sesion','l','a','b']
COND=['aciertos','omitidas','una','otra','acierto_1','sin_palabra','primera_tardia','primera_tras','sin_temprana','primera_muy']
def merge_refs(x):
 val=[v for v in x if v.startswith(('total_','ITG_','coincidente_'))]
 roll=x.groupby(KEY,as_index=False,sort=True)
 w=roll[val].mean()
 t=roll[COND].first()
 assert np.array_equal(t[KEY].values,w[KEY].values)
 return pd.concat([t,w[val]],axis=1)
def summary_cross(x,s):
 q=[];caps=[];extra=[];temporal=[];primary=[]
 for k,m in [('completa',s),('compatible',s[s.fraccion>=.8]),('identica',s[s.iguales]),('ITG4',s[(s.fraccion>=.8)&(s.ITG>=4)])]:
  caps.append(dict(escala=k,personas=m.persona.nunique(),sesiones=m.sesion.nunique(),direcciones=len(m),canales_comunes=m.n.sum(),nombres_comunes=m.nombres.sum(),mismo_orden=m.iguales.sum(),
      localizaciones_conocidas=m.conocidos.sum(),localizaciones_coinciden=m.regio_bien.sum(),ITG=m.ITG.sum()))
 for word,g in x.groupby('tipo'):
  h=merge_refs(g)
  for zone in ['total','ITG','coincidente']:
   for tag in (TAGS if zone=='total'else['alta']):
    for pos in (False,True):
     v=name(zone,tag,pos)
     if not h[v].notna().any():continue
     head=dict(referencia=word,region=zone,ventana=tag,posicion=pos)
     for label,t,n,m in pool(h,v):
      interested=(word=='visible'and label=='todo')or(word=='oculta'and label in ('aciertos','aciertos_menos_omisiones'))
      main=interested and zone=='total' and tag=='alta' and not pos
      z=dict(**head,contraste=label,pares=n,pares_b=m,**summary_t(t,interested and zone=='total'and tag in ('alta','antes')))
      q.append(z)
      if main:primary.append(z)
     if word=='erronea' or zone!='total':continue
     for code,sub in [('sin_voz_1200',h[h.primera_tardia]),('sin_voz_2000',h[h.primera_tras]),('primera_palabra',h)]:
      for label,t,n,m in pool(sub,v,original='primera'if code=='primera_palabra'else'anotada'):
       if label in ('aciertos','aciertos_menos_omisiones','omisiones','todo'):
        temporal.append(dict(**head,corte=code,contraste=label,pares=n,pares_b=m,**summary_t(t,False)))
  for k,sub in [('pasada',g[g.pasada]),('futura',g[~g.pasada]),('misma_cara',g[g.cara]),('paridad',g[g.paridad]),
    ('ambas',g[g.cara&g.paridad]),('montaje_identico',g[g.identica]),('estricta',g[g.estricta]),('eran_pistas',g[g.eran_pistas]),
    ('eran_objetivos',g[g.eran_objetivos]),('mismo_bloque',g[g.misma_ref]),('toda',g)]:
   if not len(sub):continue
   sub=merge_refs(sub)
   for pos in [False,True]:
    for sfx in (['','_signo','_preg']if k=='toda'else ['']):
     var=name('total','alta',pos)+sfx
     for label,t,n,m in pool(sub,var):
      if label in ('todo','aciertos','omisiones','aciertos_menos_omisiones'):
       extra.append(dict(referencia=word,corte=k,contraste=label,pares=n,pares_b=m,posicion=pos,via=sfx if sfx else'principal',**summary_t(t,False)))
 assert len(primary)==3
 p=pd.DataFrame(primary);p['holm3']=holm(p.p_inversion.fillna(1))
 for d,code in [(caps,'montajes'),(q,'otra_sesion'),(extra,'otra_robustez'),(temporal,'otra_habla'),(p,'otra_principales')]:write(d,code)
 m=pd.read_csv(R/'pal74_principales.tsv',sep='\t',low_memory=False)
 m['referencia']='misma'
 u=pd.concat([m,p],ignore_index=True)
 assert len(u)==6
 u['holm6']=holm(u.p_inversion.fillna(1));write(u,'seis')
 print(u[['referencia','region','contraste','pares','pares_b','personas','media','li','ls','superan','p_inversion','holm3','holm6']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':
 partial='--prueba'in sys.argv;selection='--soporte'in sys.argv
 x,s=(here('cruces'),here('montajes'))if '--recuperar'in sys.argv else analyze(partial,selection)
 if not partial and not selection and '--datos'not in sys.argv:summary_cross(x,s)
