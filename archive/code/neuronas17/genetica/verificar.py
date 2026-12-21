"""Comprobación independiente de la consulta dirigida por lectura de las posiciones y comparación directa."""
from gwas import base,table,pruebas,src,sha,write
from collections import defaultdict,Counter
import math
def verify():
 assert sha(base/'plan.md')=='ad87cd1942a1fc9439d5ad9f1ec26db8a7bf33288bd548bed0d3652946d3aa43'
 refs={r['ENSG']:r for r in table(base/'referencia'/'genes_grch37.tsv')}
 chosen={r['ENSG'] for f in ('Seattle50.tsv','Seattle_seis.tsv') for r in table(base/f)}
 bins=defaultdict(list)
 for gid in chosen&refs.keys():
  a=refs[gid]
  for b in range(int(a['inicio'])//100000,int(a['fin'])//100000+1):
   bins[(a['chr'].encode(),b)].append((gid,int(a['inicio']),int(a['fin'])))
 out=[['archivo','genes','genes_probados','genes_consulta_con_referencia','genes_consulta_verificados','genes_con_prueba_dirigida','pares_recontados']]
 for key in pruebas:
  genes=table(base/(key+'.tsv'))
  n_test=sum(bool(int(g['n_variantes'])) for g in genes)
  assert len(refs)==len(genes) and n_test==35437
  tested=0
  for a in genes:
   n=int(a['n_variantes'])
   if n:
    b=min(1.,float(a['p_min'])*n)
    for k,m in [('p_bonf_gen',1),('p_bonf_genoma',n_test),('p_bonf_cuatro',4*n_test)]:
     assert math.isclose(float(a[k]),min(1.,b*m),rel_tol=1e-10)
    if a['ENSG'] in chosen:tested+=1
   else:assert not any(a[k] for k in ('p_min','p_bonf_gen','p_bonf_genoma','p_bonf_cuatro','SNP_min'))
  # Este segundo recuento cubre el principal. En todos los archivos se verifica la corrección por gen.
  if key=='COGRES':
   found=defaultdict(list)
   with (src/f'Meta_autopsy_pet.{key}_b37_p-valueonly.txt').open('rb') as h:
    next(h)
    for line in h:
     ch,snp,pos,_,_,p=line.split()
     x=int(pos)
     for gid,low,high in bins.get((ch,x//100000),()):
      if low<=x<=high:found[gid].append((float(p),x,snp.decode()))
   targets=[a for a in genes if a['ENSG'] in chosen]
   assert len(targets)==len(chosen&refs.keys())
   for g in targets:
    r=found[g['ENSG']]
    assert len(r)==int(g['n_variantes'])
    if r:assert min(r)==(float(g['p_min']),int(g['BP_min']),g['SNP_min'])
   count=len(targets)
   pairs=sum(len(v) for v in found.values())
  else:count=pairs=''
  out.append([key,len(genes),n_test,len(chosen&refs.keys()),count,tested,pairs])
 print(out)
 write('verificacion.tsv',out)
if __name__=='__main__':verify()
