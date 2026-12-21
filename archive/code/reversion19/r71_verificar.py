"""Cotejar el paquete sin cargar pesos serializados ni ejecutar código del laboratorio.
Admite entradas primarias locales o el subconjunto público pequeño descargable."""
from pathlib import Path
import tempfile,hashlib,sys,shutil,unittest,argparse,csv
import numpy as np,pandas as pd
import r71_probar
from r71_nucleo import require
HERE=Path(__file__).parent.resolve()
def hash0(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def compare(p,q):
 x,y=[pd.read_csv(f,sep='\t',low_memory=False)for f in [p,q]]
 pd.testing.assert_frame_equal(x,y,check_dtype=False,check_exact=False,atol=1.e-9,rtol=1.e-8)
def sha():
 count=0
 for v in (HERE/'SHA256SUMS.txt').read_text(encoding='UTF8').splitlines():
  h,p=v.split('  ',1);x=(HERE/p).resolve()
  require(x.is_relative_to(HERE)and hash0(x)==h,'No coincide '+str(x))
  count+=1
 print('Huellas verificadas',count,flush=True)
def material(dir,dl,extended=False):
 import requests
 with (HERE/'fuentes.tsv').open(encoding='utf-8-sig')as f:
  for row in csv.DictReader(f,delimiter='\t'):
   if row['grupo']!='primarias'and not extended:continue
   p=dir/row['fichero']
   require(p.parent==dir and row['origen'].startswith('https://'),'Fuente no válida')
   if not p.exists()and dl:
    p.parent.mkdir(parents=True,exist_ok=True)
    for url in [row['origen'],row['alternativa']]:
     if not url:continue
     try:
      r=requests.get(url,timeout=(20,85));r.raise_for_status()
      if len(r.content)!=int(row['bytes'])or hashlib.sha256(r.content).hexdigest()!=row['sha256']:continue
      with p.open('xb')as fp:fp.write(r.content)
      break
     except requests.RequestException:continue
   require(p.exists()and hash0(p)==row['sha256'],'Falta o ha cambiado el original '+p.name)
   print('Entrada fijada',p.name,flush=True)
def verify(src=None,lab=None,cache=None,cv=False,extended=False):
 require(sys.flags.optimize==0,'No usar Python -O')
 sha()
 suite=unittest.defaultTestLoader.loadTestsFromModule(r71_probar)
 require(unittest.TextTestRunner().run(suite).wasSuccessful(),'Pruebas del núcleo')
 import auditar_auc_r7
 a,b=auditar_auc_r7.run(HERE/'muestra'/auditar_auc_r7.SOURCE)
 require(a.aciertos.sum()==1536 and a.empates.sum()==23696 and (a.rotos_favor+a.rotos_contra).sum()==16043,'AUC original')
 print('24 ventanas de la tabla sintética original',flush=True)
 from r71_dos_tareas import analyze
 with tempfile.TemporaryDirectory()as tmp:
  out=Path(tmp)
  analyze(HERE/'muestra/red/cambio',out)
  for p in out.glob('r71_dos*'):compare(p,HERE/'res'/p.name)
  print('Dos tareas, dos tandas',flush=True)
  if src is None:return
  import r7_elm,r7_elm_sens,r7_rph3a_datos,r7_gaba_humano
  from r71_aplicar import proteinas
  from r71_transporte import source
  proteinas(src,out)
  compare(out/'fracciones_71.tsv',HERE/'instancia/fracciones_71.tsv')
  r7_elm.main(src,out);r7_elm_sens.run(src,out)
  r7_rph3a_datos.analyze(src,out);r7_gaba_humano.run(src,out)
  from rdkit import RDLogger
  RDLogger.DisableLog('rdApp.*')
  x,rat=source(src,parents=False)
  b=x[x.hoja=='S2']
  cols=['Pgp_substrate','Pgp_inhibitor']
  raw=b.dropna(subset=cols)
  require(len(raw)==127,'Intersección a nivel de fila')
  grouped=b.groupby('clave')[cols]
  require(grouped.nunique().max().max()==1,'No fusionar etiquetas contradictorias')
  joint=grouped.first().dropna()
  require(len(joint)==130,'Intersección a nivel de estructura')
  t=pd.crosstab(joint.Pgp_inhibitor,joint.Pgp_substrate)
  require(t.to_numpy().tolist()==[[27,33],[18,52]],'Tabla conjunta de las dos propiedades')
  if extended:
   import r7_chembl,r7_fantom
   shutil.copyfile(HERE/'res/r7_sstr_atac_coordenadas.tsv',out/'r7_sstr_atac_coordenadas.tsv')
   r7_chembl.census(src,out);r7_fantom.run(src,out)
  if lab is not None:
   import r7_bomba_fenotipos,r7_bomba_filtros,r71_aplicar,r71_transporte,r71_exposicion
   fresh=out/'nuevo'
   r71_aplicar.run(lab,src,fresh,HERE/'muestra/red')
   for p in fresh.glob('*.tsv'):
    if p.name!='huellas.tsv':compare(p,HERE/'instancia'/p.name)
   orig=pd.read_parquet(fresh/'estado_evidencia_71.parquet')
   require(len(orig)==13972 and orig.revisar_por_cambio.sum()==479,'Estado del modelo')
   r7_bomba_filtros.summarize(lab,out)
   r7_bomba_fenotipos.run(src,lab,out)
   r71_transporte.run(src,lab,out,out/'local')
   r71_exposicion.run(src,lab,out,out/'local')
  if cv:
   import r71_clases
   r71_clases.run(src,out,out)
  if cache is not None:
   import r7_sstr_contraste as e,r7_sstr_acceso as ac,r7_girk
   e.external(pd.read_parquet(cache/'hpa.parquet'),out)
   e.regional(pd.read_parquet(cache/'regiones_vecinos.parquet'),out)
   e.mtg(pd.read_parquet(cache/'mtg_sstr.parquet'),out)
   shutil.copyfile(HERE/'res/r7_sstr_atac_coordenadas.tsv',out/'r7_sstr_atac_coordenadas.tsv')
   ac.run(cache,out);r7_girk.run(cache,out)
  n=0
  for p in sorted(out.glob('*.tsv')):
   if p.name=='fracciones_71.tsv' or p.name=='r7_sstr_atac_coordenadas.tsv':continue
   compare(p,HERE/'res'/p.name);n+=1
  print('Tablas cotejadas numéricamente',n,'y el resumen de fracciones',flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--fuentes',type=Path)
 p.add_argument('--descargar',action='store_true')
 p.add_argument('--laboratorio',type=Path)
 p.add_argument('--cache',type=Path)
 p.add_argument('--cv',action='store_true')
 p.add_argument('--extendidas',action='store_true')
 a=p.parse_args()
 if a.descargar and not a.fuentes:a.fuentes=HERE/'originales'
 if a.fuentes:material(a.fuentes,a.descargar,a.extendidas)
 elif a.laboratorio or a.cache or a.cv or a.extendidas:p.error('Especifique --fuentes o --descargar')
 verify(a.fuentes,a.laboratorio,a.cache,a.cv,a.extendidas)
 print('OK')
