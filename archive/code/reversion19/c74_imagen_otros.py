from c74_mascara import *
def inspect(tasks):
 all0=[]
 for key in tasks:
  for m,g,ids in groups(key):
   for j,(z,i)in enumerate(zip(g,ids,strict=True)):
    x=opt_read([z],i)
    assert np.array_equal(x['gids'],z['gid'][z['accepted']])
    pos=x['coord']
    assert np.isfinite(pos).all()
    f,h=np.triu_indices(len(pos),1)
    all0.append(dict(tarea=key,dia=z['step'].item(),n=len(pos),pares=len(f),
      solapadas=np.sum(x['cosine'][f,h]>0),mediana_por_sesion=np.median(x['distance'][f,h]),max_error=np.max(x['error']),
      ancho_min=int(x['W']),alto_min=int(x['H'])))
   print('Hecho',key,m['animal']+1,flush=True)
 a=pd.DataFrame(all0)
 b=a.groupby(['tarea','dia'],as_index=False).agg(sesiones=('n','size'),n=('n','sum'),pares=('pares','sum'),solapadas=('solapadas','sum'),
   mediana_distancias=('mediana_por_sesion','median'),error_centro=('max_error','max'),ancho_min=('ancho_min','min'),alto_min=('alto_min','min'))
 print(b.round(5).to_string(index=False),flush=True)
 if set(tasks)=={'MOF','EOF','CPFE'}:out(b,'imagen_otros')
if __name__=='__main__':inspect(sys.argv[1:]or ['EOF','MOF','CPFE'])
