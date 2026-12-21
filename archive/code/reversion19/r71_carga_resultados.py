"""Cambios de recurso, carga y fusiones en el mismo circuito. Comparación emparejada por semilla."""
from r71_lectura_red import complete,pair_stats,sections,paired,Path,pd,np,sys
def run(path,out):
 ref=complete(path,14);d=complete(path/'carga',14)
 tab=[];cmp=[]
 for (s,g),t in d.items():
  if g=='cambio_sin_limite':
   u=ref[s,'cambio'].sort_values(['red','prueba','ventana'])
   z=t.sort_values(['red','prueba','ventana'])
   for f in [*(f'e{i}'for i in range(8)),'r_ssv','g_gaba','r_dcv','deplecion','p_dcv','g_girk','sst_hz']:
    a=u[f].to_numpy();b=z[f].to_numpy()
    assert np.array_equal(a,b);tab.append(dict(semilla=s,grupo=g,medida=f,n=len(a),maximo=np.abs(a-b).max()))
   assert (z.q==1).all()and(z.entrega==z.r_ssv).all()
  if g.startswith('fusion_'):
   if g!='fusion_100':cmp.append((s,g,'fusion_100'))
  elif not g.endswith('_limite'):
   arm,mode=g.split('_',1)
   if mode!='referencia':cmp.append((s,g,arm+'_referencia'))
   if arm=='cambio':cmp.append((s,g,'cambio_sin_limite'))
   else:cmp.append((s,g,'cambio_'+mode))
   if arm=='dcv':cmp.append((s,g,'inversa_'+mode))
   if mode=='doble':cmp.append((s,g,arm+'_techo'))
 frame,r=sections(d)
 met=paired(r,cmp,['inicio','breve','tarde','theta_inicio','theta','post_1','post_2'])
 for nm,v in [('metricas',frame),('cotejo',pd.DataFrame(tab)),('pares',met)]:
  assert len(v)>0
  p=out/('r71_carga_'+nm+'.tsv')
  a=p.with_suffix('.nuevo');v.to_csv(a,sep='\t',index=False);a.replace(p)
 print('Controles',len(tab),'pares',len(met))
 print(frame.query('ventana=="theta"')[['semilla','grupo','q','x_ssv','r_ssv','entrega','x_dcv','r_dcv','g_gaba','g_girk','objetivo','senuelo','auc']].round(5).to_string(index=False))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
