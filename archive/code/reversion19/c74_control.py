"""Subject- and recording-level quality checks. Export no raw traces or animal IDs."""
from c74_preparar import *
from functools import lru_cache
def groups(task='OF',complete=True):
 a=defaultdict(list)
 v=[i for i in range(0,len(listed()),2)if task==info(i)[1]]
 for i in v:
  a[info(i)[0]].append(i)
 for j,(k,ix)in enumerate(sorted(a.items())):
  if not all(local(u).exists()for u in ix):
   if complete:raise OSError('Aún faltan sesiones de '+task)
   continue
  g=[load(i)for i in ix]
  assert all(t['kind']==task for t in g)
  for key in ['gen','sex','arm']:
   assert len(set(str(t[key])for t in g))==1,(task,j,key)
  h=g[0]
  meta=dict(animal=j,tarea=task,grupo=h['gen'].item(),cond=h['arm'].item(),sex=h['sex'].item(),edad=h['age'].item(),fecha=h['date'].item())
  yield meta,g,ix
def clock(x):
 t=x['t'];b=x['bt'];q=np.diff(t);v=np.diff(b)
 return dict(t_s=t[0],t_fin=t[-1],t_reg=t[-1]-t[0],t_n=len(t),min_paso=q.min(),max_paso=q.max(),no_estricto=sum(q<=0),
    bt_s=b[0],bt_fin=b[-1],bt_reg=b[-1]-b[0],bt_n=len(b),bt_salto=v.max(),bt_inverso=sum(v<=0),
    nan_xy=np.isnan(x['xy']).sum(),nan_speed=np.isnan(x.get('speed',[])).sum(),
    n_speed=len(x.get('speed',[])),sin_reloj=np.sum((t<b[0])|(t>b[-1])),delta_speed=int('speed'in x and not np.array_equal(b,x['st'])))
def quality(task='OF',complete=True):
 mice=[];sessions=[]
 for meta,g,ix in groups(task,complete):
  a=g[0];same={}
  prefix='compartido'if task=='OF'else'mapa'
  if task=='OF':
   assert len(g)==3 and [str(x['step'])for x in g]==['S1','S2','S3']
   assert all(x['t'][0]<=5 and x['t'][-1]>=665 for x in g)
   for k in ['gid','accepted','mask','mask_raw','row','cnmf_component_idx','has','ml_keep_probability','events_per_min','decision','delete','merge']:
    same[k+'_constante']=all(np.array_equal(a[k],z[k],equal_nan=(z[k].dtype.kind=='f'))for z in g)
   assert all(same[k+'_constante']for k in ['gid','accepted','mask','mask_raw','row','cnmf_component_idx']),(meta['animal'],same)
   assert all(np.diff([x['date']for x in g])>0)
   assert 'inject'in g[1]
   assert (str(g[1]['inject'][0]).lower()=='saline')==(meta['cond']=='sal')
   same.update(inyeccion_s=float(g[1]['inject_before'][0]),step12=g[1]['date'].item()-a['date'].item(),
             step23=g[2]['date'].item()-g[1]['date'].item())
  else:
   same.update(misma_tabla=all('regmat'in z and np.array_equal(a['regmat'],z['regmat'])and np.array_equal(a['regcol'],z['regcol'])for z in g))
  ids=[set(x['gid'][x['gid']>0])for x in g]
  all0=len(set.union(*ids))
  support=sum(x['accepted'].sum()for x in g)
  z=dict(**meta,sesiones=len(g),componentes=sum(len(x['gid'])for x in g),aceptadas=support,
   sin_clave=sum(np.sum(x['accepted']&(x['gid']==0))for x in g),union=all0,
   comunes=len(set.intersection(*ids)),s1=len(ids[0]),ultima=len(ids[-1]),extremos=len(ids[0]&ids[-1]),
   sin_columna=sum(np.sum(x['accepted']&~x['has'])for x in g),con_rechazo=sum(np.sum(~x['accepted']&x['has'])for x in g),
   perdidas_s1=len(ids[0]-ids[-1]),sin_entrada_s1=len(ids[-1]-ids[0]),**same)
  mice.append(z)
  for j,x in enumerate(g):
   es=x['strength'];used=x['accepted'][x['com']]
   q=dict(**meta,dia=x['step'].item(),**clock(x),n=len(x['gid']),aceptadas=x['accepted'].sum(),eventos=len(es),negativos=np.sum(es<0),
        positivos=np.sum(es>0),eventos_aceptados=sum(used),negativos_aceptados=np.sum(used&(es<0)),
        repeticiones=int(x.get('events_list',len(es)))-len(es),eventos_lista=int(x.get('events_list',0)))
   sessions.append(q)
 return pd.DataFrame(mice),pd.DataFrame(sessions)
def allqc(task='OF',complete=True):
 m,t=quality(task,complete)
 rows=[];inds=[];pres=[]
 for keys,a in m.groupby(['grupo','cond']):
  x=dict(tarea=task,grupo=keys[0],cond=keys[1],animales=len(a),hembras=sum(a.sex=='F'),edad_min=a.edad.min(),edad_max=a.edad.max(),
         edad_media=a.edad.mean(),dias_cohorte=a.fecha.max()-a.fecha.min())
  for k in a.columns.drop(['grupo','cond','tarea','animal','sex','edad','fecha']):
   if k in ('inyeccion_s','step12','step23'):
    x[k+'_min']=a[k].min();x[k+'_max']=a[k].max()
   else:x[k]=a[k].sum()
  rows.append(x)
 for (grupo,cond,dia),a in t.groupby(['grupo','cond','dia']):
  z=dict(tarea=task,grupo=grupo,cond=cond,dia=dia,animales=len(a))
  for k in 't_s t_fin t_reg t_n min_paso max_paso bt_s bt_fin bt_reg bt_n bt_salto'.split():
   z[k+'_min']=a[k].min();z[k+'_max']=a[k].max()
  for k in 'no_estricto bt_inverso nan_xy nan_speed n_speed sin_reloj delta_speed'.split():z[k]=a[k].sum()
  inds.append(z)
  pres.append(dict(tarea=task,grupo=grupo,cond=cond,dia=dia,animales=len(a),
    **{k:a[k].sum()for k in 'n aceptadas eventos negativos positivos eventos_aceptados negativos_aceptados repeticiones eventos_lista'.split()}))
 a=pd.DataFrame(rows)
 print(a[['tarea','grupo','cond','animales','hembras','sesiones','edad_min','edad_max','union','comunes','sin_clave','sin_columna']].to_string(index=False),flush=True)
 if complete:
  for key,df in [('soporte',rows),('relojes',inds),('cuentas',pres)]:out(df,task+'_'+key)
 return a,t
if __name__=='__main__':
 for task in sys.argv[1:]or ['OF','CPFE','MOF','EOF']:allqc(task)
