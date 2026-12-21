"""Une por ENSG exacto sin versión. No armoniza sinónimos entre GENCODE 19 y anotación neuronal."""
from gwas import base,write,table,pruebas,num,sha

def run():
 p=base.parent/'resultados'/'principal.tsv'
 if not p.exists():raise FileNotFoundError(p)
 raw=table(p)
 assert {'Ensembl','gen','r','p','q','puesto'}<=set(raw[0])
 assert len(set(r['Ensembl'] for r in raw))==len(raw)
 sel=sorted((r for r in raw if r['puesto'] and float(r['puesto'])<=50),key=lambda r:float(r['puesto']))
 assert len(sel)==50 and [int(float(r['puesto'])) for r in sel]==list(range(1,51))
 assert [float(r['p']) for r in sel]==sorted(float(r['p']) for r in sel)
 assert not any('.' in r['Ensembl'] for r in sel)
 ids={r['Ensembl'] for r in raw}
 sixfile=p.with_name('seis.tsv')
 six=table(sixfile)
 assert {r['gen'] for r in six}=={'NAMPT','SYP','WWC1','NRN1','SARM1','NMNAT2'}
 assert len(six)==6 and all(r in raw for r in six)
 detail6=[['ENSG','gen_Seattle','puesto_Seattle','r_Seattle','p_Seattle','q_Seattle','archivo','estado','chr','n_variantes','p_min','p_bonf_gen','p_bonf_genoma','p_bonf_cuatro','SNP_min']]
 full=[['ENSG','gen_Seattle','puesto_Seattle','r_Seattle','p_Seattle','q_Seattle','gen_GENCODE19','chr','estado','n_variantes']]
 for k in pruebas:full[0]+=[k+'_'+v for v in ['p_min','p_bonf_gen','p_bonf_genoma','SNP_min']]
 out=[['puesto','ENSG','gen_Seattle','r_Seattle','p_Seattle','q_Seattle','gen_GENCODE19','estado','n_variantes','p_min','p_bonf_gen','p_bonf_genoma','p_bonf_50','p_bonf_200','SNP_min']]
 for k in pruebas[1:]:out[0]+=[k+'_'+v for v in ['p_min','p_bonf_gen','p_bonf_genoma','p_bonf_50','p_bonf_200','SNP_min']]
 detalle=[['puesto','ENSG','gen_Seattle','archivo','estado','n_variantes','p_min','p_bonf_gen','p_bonf_genoma','p_bonf_50','p_bonf_200','SNP_min']]
 summary=[['archivo','genes_Seattle','con_ENSG_ref','con_variantes','top50_con_ENSG_ref','top50_con_variantes','p_gen_menor_0.05','p_50_menor_0.05','p_200_menor_0.05','primero_ENSG','primero_gen','primero_p_bonf_gen','primero_p_bonf_50']]
 for j,key in enumerate(pruebas):
  g={r['ENSG']:r for r in table(base/(key+'.tsv')) if r['ENSG'] in ids}
  tested=sum(bool(r['p_min']) for r in g.values())
  for i,s in enumerate(raw,1):
   gid=s['Ensembl']
   a=g.get(gid,{})
   n=a.get('n_variantes','')
   status='sin_ENSG_en_GENCODE19' if not a else 'sin_variantes' if n=='0' else 'con_prueba'
   if not j:full.append([gid,s['gen'],s['puesto'],s['r'],s['p'],s['q'],a.get('gen',''),a.get('chr',''),status,n])
   else:assert full[i][8:10]==[status,n]
   full[i]+=[a.get(v,'') for v in ['p_min','p_bonf_gen','p_bonf_genoma','SNP_min']]
  for s in six:
   gid=s['Ensembl']
   a=g[gid]
   status='con_prueba' if a['p_min'] else 'sin_variantes'
   detail6.append([gid,s['gen'],s['puesto'],s['r'],s['p'],s['q'],key,status,a['chr'],a['n_variantes'],a['p_min'],a['p_bonf_gen'],a['p_bonf_genoma'],a['p_bonf_cuatro'],a['SNP_min']])
  order=[]
  for i,s in enumerate(sel,1):
   gid=s['Ensembl']
   a=g.get(gid,{})
   n=a.get('n_variantes','')
   status='sin_ENSG_en_GENCODE19' if not a else 'sin_variantes' if n=='0' else 'con_prueba'
   if status=='con_prueba':
    y=float(a['p_bonf_gen'])
    vals=[a['p_min'],a['p_bonf_gen'],a['p_bonf_genoma'],num(min(1.,y*50)),num(min(1.,y*200)),a['SNP_min']]
    order.append((y,float(a['p_min']),gid,s['gen']))
   else:vals=['']*6
   if j==0:
    out.append([i,gid,s['gen'],s['r'],s['p'],s['q'],a.get('gen',''),status,n,*vals])
   else:
    assert out[i][7:9]==[status,n]
    out[i]+=vals
   detalle.append([i,gid,s['gen'],key,status,n,*vals])
  y,p0,t,b=min(order)
  summary.append([key,len(ids),len(g),tested,sum(r['Ensembl'] in g for r in sel),len(order),*[sum(v*k<.05 for v,_,_,_ in order) for k in (1,50,200)],t,b,num(y),num(min(1.,y*50))])
  print(summary[-1])
 write('Seattle_todos.tsv',full)
 write('Seattle_seis.tsv',detail6)
 write('Seattle50.tsv',out)
 write('Seattle50_largo.tsv',detalle)
 write('Seattle50_resumen.tsv',summary)
 write('Seattle50_fuente.tsv',[['ruta','SHA256'],['../resultados/principal.tsv',sha(p)],['../resultados/seis.tsv',sha(sixfile)]])
if __name__=='__main__':run()
