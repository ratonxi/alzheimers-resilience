"""After seeing the primary results, test timing and exact order more stringently."""
from pal74_actividad import *
from pal74_entre import merge_refs
def equalize(g,var,sub='todo'):
 x=g[g[var].notna()].copy()
 if sub=='bien':x=x[x.aciertos]
 if sub=='mal':x=x[x.omitidas]
 x['u']=x[['ia','ib']].min(axis=1);x['v']=x[['ia','ib']].max(axis=1)
 keys=['persona','sesion','a','b','u','v']
 a=x.groupby(keys+['orden_igual'])[var].agg(['size','mean']).unstack().dropna()
 if not len(a):return pd.Series(dtype=float),0,0
 size=np.minimum(a['size'][True],a['size'][False])
 value=.5*(a['mean'][True]+a['mean'][False])
 q=pd.DataFrame(dict(suma=value*size,n=size,usados=a['size'].sum(axis=1))).groupby(level='persona').sum()
 q=q[q.n>=5]
 return q.suma/q.n,q.n.sum()*2,q.usados.sum()
def study(x,ref):
 y=x.copy();r=[];balanced=[]
 for pos in (False,True):
  a=name('total','alta',pos);b=name('total','antes',pos)
  y['diferencia']=y[a]-y[b]
  for mode,t in [('unica',y),('estricta',y[y.estricta]if 'estricta'in y else y.iloc[:0]),('sin_voz',y[y.primera_tardia]),
                  ('sin_dos',y[y.copia==0]if 'copia'in y else y.iloc[:0])]:
   if not len(t):continue
   for label,q,u,w in pool(t,'diferencia'):
    whether=(label in ('todo','aciertos_menos_omisiones'))and mode=='unica'and(ref=='misma'or (ref=='oculta'and not pos))
    r.append(dict(referencia=ref,posicion=pos,seleccion=mode,contraste=label,pares=u,pares_b=w,prueba=whether,**summary_t(q,True if whether else False)))
   if ref!='misma':continue
   for tag,var in [('alta',a),('antes',b),('diferencia','diferencia')]:
    for group in ('todo','bien','mal'):
     v,n,m=equalize(t,var,group)
     sel=tag!='antes'and group=='todo'and mode=='unica'and not pos
     balanced.append(dict(referencia=ref,posicion=pos,seleccion=mode,contraste='igual_'+tag,corte=group,pares=n,brutos=m,prueba=sel,**summary_t(v,sel)))
 return r,balanced
def displace(i):
 e=info(i);v=loaded(e);m=e['idx'];l=len(m)
 r,c=I[MATCH],J[MATCH]
 cols={}
 # compare each chronological query pair with the same predicted study slots on all lists
 for tag in ('alta','antes'):
  z,good=sample(v,tag)
  a=np.arange(l)[:,None,None]
  b=(a+np.arange(l)[None,:,None])%l
  p=m[:,None,r];q=m[:,None,c]
  x=z[b,0,p];y=z[b,0,q]
  j=np.broadcast_to(z[a,1,r],x.shape);k=np.broadcast_to(z[a,1,c],x.shape)
  f=sim(x,y,j,k,good)[0];assert f.shape==(l,l,6)
  assert np.all(np.isfinite(f))
  cols['base_'+tag]=f[:,0].ravel()
  cols['ajenas_'+tag]=f[:,1:].mean(1).ravel()
  cols['cercanas_'+tag]=f[:,[1,-1]].mean(1).ravel()
 t=simple(e,r,c)
 return pd.concat([t,pd.DataFrame(cols)],axis=1)
def other_lists(x):
 z=pd.concat([displace(i)for k,ss in groups0().items()for i in ss],ignore_index=True)
 ix=['persona','sesion','l','a','b']
 z=z.merge(x[ix+['total_alta','total_antes']],on=ix,how='left',validate='one_to_one')
 assert np.allclose(z.base_alta,z.total_alta)and np.allclose(z.base_antes,z.total_antes)
 records=[]
 for mode,b in [('toda',z),('mismo_orden',z[z.orden_igual]),('inverso',z[~z.orden_igual])]:
  t=b.copy()
  for stage in ['alta','antes','diferencia']:
   for ref in ('base','ajenas','cercanas'):
    k=ref+'_'+stage
    if stage=='diferencia':t[k]=t[ref+'_alta']-t[ref+'_antes']
    q=t.groupby('persona')[k].mean()
    records.append(dict(orden=mode,medida=stage,tipo=ref,**summary_t(q,False)))
    if ref!='base':
     d=t['base_'+stage]-t[k]
     g=d.groupby(t.persona).mean()
     records.append(dict(orden=mode,medida=stage,tipo='frente_'+ref,**summary_t(g,False)))
 return records
def run():
 x=here('internas');x=x[(x.copia!=2)&x.igual_paridad].copy()
 same=(x.a==x.ia)|(x.b==x.ib)
 cross=(x.a==x.ib)|(x.b==x.ia)
 assert (same|cross).all()
 print('Sin lugar común',sum(~(same|cross)),flush=True)
 a,b=study(x,'misma');m=here('cruces')
 for tag in ('oculta','visible'):
  v=merge_refs(m[m.tipo==tag]);s,_=study(v,tag);a+=s
 a,b=pd.DataFrame(a),pd.DataFrame(b)
 t=pd.concat([a[a.prueba],b[b.prueba]],ignore_index=True);assert len(t)==8
 t['holm8']=holm(t.p_inversion.fillna(1))
 for tab,code in [(a,'posterior_previa'),(b,'equilibrio'),(t,'ocho_controles')]:write(tab,code)
 print(t[['referencia','posicion','contraste','pares','personas','media','li','ls','p_inversion','holm8']].round(6).to_string(index=False),flush=True)
 cards=other_lists(x);write(cards,'desplazar')
 print(pd.DataFrame(cards).query("orden=='toda' and tipo in ('base','ajenas','frente_ajenas')")[['medida','tipo','personas','media','li','ls']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':run()
