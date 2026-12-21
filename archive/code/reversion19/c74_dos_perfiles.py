"""Two-session application of the EOF profile controls. Condition on an accepted active source."""
from c74_dos_mapa import *
from c74_residual import readall
from c74_vecino import series,profiles,closest,compare,anchor_events
from c74_velocidad import speed
from c74_otras_matrices import behavior_grid
from c74_pruebas import fit,holm
def feats(task,z,start,end):
 f=behavior_grid(z,start,end)
 if task!='CPFE':return f,f
 return f,dict(f,x=np.column_stack([f['x'],speed(z,start,end)[1],speed(z,start,end,1)[1]]))
def measures(t,x,g,task,meta,start,end):
 vectors=[feats(task,z,start,end)for z in g]
 w=[v[-1]for v in vectors]
 events=[anchor_events(z,b,start,end)for z,b in zip(g,w)]
 modes=['C','rapida','aumento','residual','pc3','eventos','solo_eventos']+(['sin_v']if task=='CPFE'else[])
 setups=[]
 for j in (0,1):
  q=t[t.sentido==j];truth=q[q.conocida&(q.n_fuente>0)]
  truth=truth[counts(g[1-j],start,end)[truth.ref]>0]
  K=truth[['idx','ref']].to_numpy(dtype=int)
  if len(K)<8:continue
  base=q[q.principal&(q.n_fuente>0)]
  miss=base[~base.conocida&~base.seleccionada]
  known=base[base.conocida&base.coincide&(base.n_destino>0)]
  for which,sel in [('candidata',miss),('referencia',known)]:
   if not len(sel):continue
   info=sel[['idx','j']].to_numpy(dtype=int)
   rivals=closest(x[1-j],info[:,1],q[q.principal].j.to_numpy(),g[1-j]['snr'])
   setups.append((j,which,K,sel,info,rivals))
 rows=[]
 for mode in modes:
  if mode=='solo_eventos':U=events
  else:U=[series(a,y[int(mode!='sin_v')],mode)for a,y in zip(x,vectors)]
  for j,which,K,sel,info,rivals in setups:
   a,b=x[j],x[1-j];anchors=mode=='eventos';idx=info[:,1]
   V,A=profiles(a,U[j],K[:,0],info[:,0],events[j]if anchors else None)
   W,B=profiles(b,U[1-j],K[:,1],np.arange(len(b['tag'])),events[1-j]if anchors else None)
   filters={'principal':np.ones(len(sel),bool),'estricto':sel.estricto.to_numpy()}
   if which=='candidata':
    filters.update(sin_fusion=sel.decision.eq('delete').to_numpy(),con_prob=sel.prob.notna().to_numpy(),
        con_eventos=(sel.n_destino>0).to_numpy(),fusion=sel.decision.eq('from_merge').to_numpy())
   for rule,yes in filters.items():
    if not yes.any():continue
    for name,p in rivals.items():
     h,y=compare(b,idx[yes],V[yes],W,A[yes],B,p[yes])
     rows.append(dict(**meta,sentido=j,anclas_id=int(sel.anclas.iloc[0]),anclas_activas=len(K),clase=which,modo=mode,
           regla=rule,vecina=name,**h))
 return rows
def aggregate(a,key):
 rows=[]
 for (task,kind,mode,label,who),b in a.groupby(['tarea','clase','modo','regla','vecina']):
  meta=dict(tarea=task,clase=kind,modo=mode,regla=label,vecina=who)
  groups0=[('todos','todos',b),('50','todos',b[b.anclas_id>=50])]
  if task=='CPFE':
   groups0.extend((g,'todos',z)for g,z in b.groupby('grupo'))
   if mode in('C','rapida')and label in ('principal','con_eventos')and who=='rechazada':
    groups0.extend((g,c,z)for (g,c),z in b.groupby(['grupo','cond']))
  for gr,arm,v in groups0:
   if not len(v):continue
   tmp=v.groupby('animal')[['propia','rival','ventaja','acierto','distancia','solapa']].mean()
   for k in ('propia','rival','ventaja','acierto','distancia','solapa'):
    rows.append(dict(**meta,grupo=gr,cond=arm,medida=k,n=v.n.sum(),util=v.util.sum(),direcciones=len(v),n_sin=tmp[k].isna().sum(),
            comparaciones=v.anclas.sum(),**fit(tmp[k],k=='ventaja'and gr=='todos'and arm=='todos')))
 t=pd.DataFrame(rows)
 h=t.query("medida=='ventaja'and clase=='candidata'and grupo=='todos'and cond=='todos'and regla=='principal'and modo=='C'and vecina=='rechazada'")
 if len(h)==2:t.loc[h.index,'holm2']=holm(h.p_signos)
 t.loc[t.p_signos.notna(),'holm_todos']=holm(t.loc[t.p_signos.notna(),'p_signos'])
 out(t,key)
 z=t.query("medida=='ventaja'and regla=='principal'and grupo=='todos'and cond=='todos'and vecina=='rechazada'")[['tarea','clase','modo','n','util','n_animales','media','li','ls','positivos','p_signos','holm2']].round(5)
 print(z.to_string(index=False),flush=True)
def go(key='dos_mapa',name='dos_perfiles'):
 v=[]
 for task in ('CPFE','MOF'):
  t=private_read(key+'_'+task)
  start,end=windows(task)[0]
  for m,g,ids in groups(task):
   a=t[(t.animal==m['animal'])&t.apta]
   if len(a)==0:continue
   x=[readall(i)for i in ids]
   v.extend(measures(a,x,g,task,m,start,end))
   print(task,m['animal']+1,flush=True)
 h=pd.DataFrame(v);private(h,name);aggregate(h,name)
if __name__=='__main__':go()
