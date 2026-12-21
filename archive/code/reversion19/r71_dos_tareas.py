"""Cotejar en la misma arquitectura la capacidad de sustituir y conservar una respuesta."""
from r71_lectura_red import *
from r71_nucleo import second
def trial(v,name,z):
 t=v[v.prueba==name].sort_values('red')
 h,c,scale=counts(t)
 assert t.red.is_monotonic_increasing and t.red.nunique()==64
 peak=c.max(1);total=c.sum(1)
 best=np.delete(c,z,axis=1).max(1)
 target=c[:,z]
 unique=(c==peak[:,None]).sum(1)==1
 margin=(target-best)/scale
 hits=target>best
 even=(target==peak)/(c==peak[:,None]).sum(1)
 return c,dict(acierta=hits,empata=(~unique)&(total>0),silencio=total==0,
  retiene=c[:,0]>c[:,1:].max(1),nuevo=c[:,1]>np.delete(c,1,1).max(1),margen=margin,
  dividido=even,con_actividad=total>0,ganador=unique,primer_hz=c[:,0]/scale,segundo_hz=c[:,1]/scale,
  max_hz=peak/scale,ambigua_hz=c[:,2:4].max(1)/scale)
def summarize(g,seed,w,a):
 x,b=trial(a,'cambio',1);y,c=trial(a,'distractor',0)
 base=second(x,y)
 v=dict(semilla=seed,grupo=g,ventana=w,**base)
 for k,r in [('valida',b),('ambigua',c)]:
  for name,z in r.items():
   v[k+'_'+name]=z.sum()if z.dtype==bool else z.mean()
  for name in ['con_actividad','ganador']:
   subset=r[name]
   v[k+'_si_'+name]=r['acierta'][subset].mean()if subset.any()else np.nan
 v['puntuacion_empates']=(b['dividido'].mean()+c['dividido'].mean())/2
 v['puntuacion_condicional']=.5*(v['valida_si_con_actividad']+v['ambigua_si_con_actividad'])
 vals=dict(cambio=b['acierta'],retencion=c['acierta'],ambas=b['acierta']&c['acierta'],
     puntuacion=.5*b['acierta']+.5*c['acierta'],empates=.5*b['dividido']+.5*c['dividido'],
     margen_cambio=b['margen'],margen_retencion=c['margen'],sigue_primera=b['retiene'])
 assert v['ambas']==vals['ambas'].sum() and v['puntuacion']==vals['puntuacion'].mean()
 return v,vals
def analyze(root,out):
 z=complete(root,12)
 rows=[];data={};effects=[];control=[]
 for (s,key),t in z.items():
  for w,u in t[t.ventana.isin(['nueva','breve2','tarde2'])].groupby('ventana'):
   r,a=summarize(key,s,w,u);rows.append(r);data[(s,key,w)]=a
  if key.endswith('_unica'):continue
  early=t[t.ventana.isin(['theta_inicio','theta','post_1'])]
  v=early[early.prueba=='cambio'].set_index(['red','ventana'])[E].sort_index()
  k=early[early.prueba=='distractor'].set_index(['red','ventana'])[E].sort_index()
  r=pd.concat([pd.read_parquet(p)for p in root.parent.glob(f'{key}_{s}_*.parquet')])
  r=r[(r.prueba=='pista')&r.ventana.isin(['theta_inicio','theta','post_1'])].set_index(['red','ventana'])[E].sort_index()
  assert len(v)==192 and v.equals(k)and v.equals(r)
  control.append(dict(semilla=s,grupo=key,mediciones=v.size,entre_ramas=(v!=k).sum().sum(),con_original=(v!=r).sum().sum()))
 rng=np.random.default_rng(411523)
 weights=rng.multinomial(64,np.ones(64)/64,size=10000)/64
 for (s,key,w),v in data.items():
  if key.endswith('_unica'):continue
  for other in ['sana','cambio','dcv',key+'_unica']:
   if other==key or (s,other,w)not in data:continue
   ctrl=data[(s,other,w)]
   for metric,p in v.items():
    d=p.astype(float)-ctrl[metric].astype(float)
    up=(d>0).sum();dn=(d<0).sum()
    effects.append(dict(semilla=s,a=key,b=other,ventana=w,medida=metric,n=len(p),mayor=up,menor=dn,empate=64-up-dn,
      p_signo=stats.binomtest(up,up+dn).pvalue if up+dn else 1.,**ci(d.mean(),weights@d)))
 z=pd.DataFrame(rows)
 for name,q in [('diseno',pd.DataFrame(control)),('tareas',z),('pareadas',pd.DataFrame(effects))]:
  q.to_csv(out/('r71_dos_'+name+'.tsv'),sep='\t',index=False)
 print(z[z.ventana=='tarde2'][['grupo','semilla','actualiza','retiene','ambas','sin_respuesta_ambigua','ambigua_empata','puntuacion','puntuacion_empates','puntuacion_condicional']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':analyze(*map(Path,sys.argv[1:]))
