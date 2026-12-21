"""Pruebas de integridad sin red. --hashes recalcula los 53 GB de fuentes."""
from pathlib import Path
import os,json,csv,hashlib,sys,gzip
from collections import Counter
os.chdir(Path(__file__).parent)
def read(p):
 op=gzip.open if str(p).endswith('.gz') else open
 with op(p,'rt',encoding='utf-8-sig',newline='') as f:
  return list(csv.DictReader(f,delimiter='\t'))
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
raw=read('fuentes.tsv')
assert len(raw)==len({r['ruta'] for r in raw})
for r in raw:
 p=Path(r['ruta'])
 assert p.is_file() and p.stat().st_size==int(r['bytes']),r['ruta']
 if '--hashes' in sys.argv:assert sha(p)==r['sha256'],r['ruta']
print('Fuentes',len(raw),'SHA-256 diferentes',len({r['sha256'] for r in raw}),'bytes',sum(int(r['bytes']) for r in raw))
new=[r for r in raw if r['estado']=='descarga']
print('Recuperadas',len(new),'bytes',sum(int(r['bytes']) for r in new))
people=read('integrado/personas.tsv')
visits=read('integrado/visitas.tsv')
ids={r['id'] for r in people}
assert len(people)==len(ids)==84
assert len(visits)==len({(r['id'],r['visit']) for r in visits})==639
assert {r['id'] for r in visits}<=ids and len({r['id'] for r in visits})==81
assert sum(bool(r['casi']) for r in people)==69
assert sum(bool(r['casi']) and int(r['adnc'])>=2 for r in people)==49
assert all(int(r['filas_distintas'])==0 for r in read('integrado/concordancia.tsv'))
assert all(int(r['grupos_con_diferencias'])==0 for r in read('sea/nucleos/resumen_contrastes.tsv'))
assert len(read('integrado/genes.tsv'))==36601
assert len(read('integrado/mount_muestras.tsv'))==2004
assert sum(r['elegible_anterior']=='True' for r in read('integrado/mount_personas.tsv'))==84
assert len(set(r['sha256'] for r in read('integrado/MIT_indice.tsv')))==1360
assert sum(int(r['p_coincide_rel_0.005']) for r in read('integrado/genetica_cotejo.tsv'))==484
assert len(set(r['SNP'] for r in read('integrado/genetica_coeficientes_publicados.tsv')))==443
assert len(read('catalogo.tsv'))==35
for r in read('catalogo.tsv'):assert Path(r['local']).exists(),r['local']
assert len(read('sea/regiones.tsv'))==2
for region in ['HIP','MTG']:
 report=read('integrado/'+region+'_integridad.tsv')[0]
 assert report['coincide_con_agregados']=='OK'
 assert int(report['nucleos'])=={'HIP':208843,'MTG':1178694}[region]
 assert len(read('integrado/'+region+'_nucleos_con_senal.tsv.gz'))==int(report['grupos'])
 print(region,report['nucleos'],'núcleos',report['grupos'],'grupos',report['genes_panel'],'genes comprobados')
g=json.loads(Path('integrado/disponibilidad.json').read_text(encoding='utf8'))
assert len(g['genes'])==87
for k,series in g['datos'].items():
 z=[t for reg in series.values() for t in reg.values()]
 for n,m,nn,c,e in z:
  assert 0<=m<=n<=84 and nn>=n and len(c)==len(e)==87
  assert all(0<=a<=n and 0<=b<=min(a,m) for a,b in zip(c,e))
 counts=(sum(x[0] for x in z),sum(x[2] for x in z))
 assert counts=={'publicado':(12479,6013346),'sensibilidad':(12402,5990491)}[k]
 print(k,counts)
print('Todas las comprobaciones superadas.')
