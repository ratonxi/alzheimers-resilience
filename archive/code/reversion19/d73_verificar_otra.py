"""Control de dirección, presencia, superposición de tiempos y multiplicidad. Sin diagnósticos ni publicación de identificadores."""
from d73_base import *
from collections import Counter,defaultdict
def key(a):
 return hashlib.sha256(np.ascontiguousarray(a,dtype='<f8').tobytes()).hexdigest()
def versions(n):
 a={};groups=defaultdict(list);stim=defaultdict(list)
 trains0=defaultdict(list)
 for i,h,q in ids(n):
  v=trains(q);keys=tuple(key(x)for x in v)
  groups[keys].append((i,h))
  for j,k in enumerate(keys):
   if len(v[j])>=20:trains0[k].append((i,h))
  if n=='000004':
   mask=q['stim_phase']=='learn'
   stim[key(q['stim_on_time'][mask])].append((i,h))
  count=pd.DataFrame([quality(x)for x in v])
  a[i]=dict(ses=i,per=h,unidades=len(v),vacias=sum(len(x)==0 for x in v),desorden=count.desorden.sum(),rapida=(count.corta>.01).sum(),depurar=count.depurar.sum(),disparos=sum(map(len,v)),duplicada=False,aprendizaje_repetido=False)
 for vals in groups.values():
  if len(vals)>1:
   assert len(set(m for j,m in vals))==1
   for j,_ in vals:a[j]['duplicada']=True
 for vals in stim.values():
  if len(vals)>1:
   for j,_ in vals:a[j]['aprendizaje_repetido']=True
 b=pd.DataFrame(list(a.values()))
 rep=sum((len(v)-1)*len(k) for k,v in groups.items()if len(v)>1)
 u0=sum(len(v)-1 for k,v in trains0.items()if len(v)>1)
 summary=dict(datos=n,personas=b.per.nunique(),sesiones=len(b),sesiones_trenes_identicos=b.duplicada.sum(),sesiones_mismos_inicio=b.aprendizaje_repetido.sum(),
    unidades=b.unidades.sum(),unidades_repetidas_en_bloque=rep,unidades_repetidas_min_20=u0,vacias=b.vacias.sum(),desorden=b.desorden.sum(),
    rapida=b.rapida.sum(),depurar=b.depurar.sum(),disparos=b.disparos.sum())
 return b,summary
def perf(y,w):
 assert set(np.unique(y))=={0,1}
 return stats.mannwhitneyu(w[y==1],w[y==0],method='asymptotic').statistic/((y==1).sum()*(y==0).sum())
def core(q):
 l=q['stim_phase']=='learn';r=q['stim_phase']=='recog';assert np.all(l^r)
 items=q['pic'];cat=q['stimCategory'].astype(int)
 assert np.unique(items[l]).size==sum(l)and np.unique(items[r]).size==sum(r)
 match=np.isin(items,items[l]);trained=q['new_old_labels_recog']=='1'
 assert not ((r&match)&~trained).any()
 ref=pd.Index(items[l]).get_indexer(items[r])
 act=ref>=0
 assert ((cat[r][act])==cat[l][ref[act]]).all()
 assert (q['stim_on_time'][r][act]>q['stim_off_time'][l][ref[act]]).all()
 # Keep explicit nonmatches, and only the old pictures that can be tracked back to an encoding event.
 use=r&((~trained)|match)
 return l,r,use,match,trained,items,cat
def one(i,h,q):
 l,r,use,match,trained,items,cat=core(q)
 w=q['response_value'];assert np.isin(w[r],np.arange(31,37)).all()
 ve=q['clk'];tr=q['ttl']
 onset=q['stim_on_time'];off=q['stim_off_time']
 assert np.array_equal(np.unique(cat[l]),np.arange(1,6))
 y=trained[r].astype(int)
 z=np.array([np.isin(q['response_time'][r][w[r]==j],ve[tr==j]).size-np.isin(q['response_time'][r][w[r]==j],ve[tr==j]).sum()for j in range(31,37)])
 u=areas(q)
 out=dict(ses=i,per=h,aprende=int(l.sum()),prueba=int(r.sum()),antiguas=int(y.sum()),repetida_1=int((match&r&trained).sum()),repetida_0=int((match&r&(~trained)).sum()),
  sin_origen=int((r&trained&(~match)).sum()),nuevas=int((r&~trained).sum()),cero_recuerda=int(((w>=34)&r&~trained).sum()),uno_recuerda=int(((w>=34)&r&trained).sum()),
  n_usar=int(use.sum()),ttl_inicio_distinto=int((~np.isin(onset,ve[tr==1])).sum()),ttl_fin_distinto=int((~np.isin(off,ve[tr==2])).sum()),ttl_respuesta_distinta=int(z.sum()),
  duracion_min=(off-onset).min(),latencia_min=(q['response_time'][r]-onset[r]).min(),auc_1=perf(y,w[r]),auc_0=perf(1-y,w[r]))
 for area in REG:out[area]=int(sum(u==area))
 return out
def meta():
 b,check=versions('000004')
 m=pd.DataFrame([one(i,h,q)for i,h,q in ids('000004')])
 return b.merge(m,on=['ses','per'],validate='1:1')
def check():
 z=[]
 for n in DATA+['000004']:
  u,v=versions(n);z.append(v)
 print(pd.DataFrame(z).to_string(index=False),flush=True);save(z,'integridad')
 t=meta()
 t.to_parquet(C/'meta04.parquet',index=False)
 rows=[]
 for kind,s in [('todos',t),('cien',t[t.aprende==100]),('incompleta',t[t.aprende!=100]),('cien_sin_solapamiento',t[t.aprende.eq(100)&~t.duplicada]),('sin_duplicadas',t[~t.duplicada])]:
  a=dict(grupo=kind,sesiones=len(s),personas=s.per.nunique())
  for k in ['aprende','prueba','antiguas','repetida_1','repetida_0','sin_origen','nuevas','cero_recuerda','uno_recuerda','n_usar','ttl_inicio_distinto','ttl_fin_distinto','ttl_respuesta_distinta','hippocampus','amygdala']:a[k]=int(s[k].sum())
  for k in ['hippocampus','amygdala']:a[k+'_personas']=s[s[k]>0].per.nunique()
  for k in ['auc_1','auc_0']:a[k]=s[k].mean()
  for k in ['duracion_min','latencia_min']:a[k]=s[k].min()
  a['sesiones_con_respuesta_distinta']=int((s.ttl_respuesta_distinta>0).sum())
  rows.append(a)
 print(rows[0],flush=True);save(rows,'etiqueta04')
if __name__=='__main__':check()
