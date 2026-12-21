from c74_residual import *
def task0(task):
 rr=[]
 for m,g,ids in groups(task):
  for i,z in zip(ids,g,strict=True):
   if task=='OF':
    assert z['mask_raw']==g[0]['mask_raw']
    ref=ids[0]
   else:ref=None
   if not cropfile(i).exists()and (ref is None or i==ref):extract(i,z)
   y=export(i,z,'--verificar'in sys.argv,ref)
   a=z['accepted']
   for key,sel in [('aceptada',a),('rechazada',~a)]:
    rr.append(dict(dia=z['step'].item(),muestra=key,n=sel.sum(),sesiones=1,sin_masa=sum(y['stats'][sel,0]==0),
        C_constante=sum(y['C_cambios'][sel]==0),res_constante=sum(y['residual_cambios'][sel]==0),
        variacion_total=sum(y['C_act'][sel]==y['C'].shape[0]//120),con_eventos=sum(z['has'][sel])))
  print(task,m['animal']+1,flush=True)
 x=pd.DataFrame(rr).groupby(['dia','muestra'],as_index=False).sum(numeric_only=True)
 out(x,'residual_'+task);print(x.to_string(index=False),flush=True)
if __name__=='__main__':
 for task in sys.argv[1:]or ['CPFE','MOF','OF']:
  if not task.startswith('--'):task0(task)
