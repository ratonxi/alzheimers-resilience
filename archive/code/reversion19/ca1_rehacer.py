"""Reproduce the CA1 reanalysis. All downloads public, no participant data or login."""
from pathlib import Path
import sys,os,runpy,argparse,time
ROOT=Path(__file__).resolve().parent
def run():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--cache',type=Path,default=ROOT/'datos')
 p.add_argument('--download',action='store_true',help='Obtener hasta 14.85 GB de datos NWB de DANDI.')
 p.add_argument('--only-counts',action='store_true',help='Solo cotejo de las ventanas y las cotas.')
 p.add_argument('--only-check',action='store_true',help='Solo comprobar por programación dinámica las tablas distribuidas, sin datos ni dependencias.')
 args=p.parse_args()
 assert __debug__ and sys.version_info>=(3,11)
 for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):os.environ[k]='1'
 os.environ['REV_CACHE']=str(args.cache.resolve())
 dest=ROOT/'res';t0=time.time()
 def step(file,*a):
  old=sys.argv
  try:
   sys.argv=[str(ROOT/(file+'.py'))]+[str(v) for v in a]
   print('==>',file,round(time.time()-t0,1),flush=True)
   runpy.run_path(sys.argv[0],run_name='__main__')
  finally:sys.argv=old
 if args.only_check:
  step('ca1_certificado',ROOT/'tablas');return
 local=args.cache.resolve()/'dandi47'
 dest.mkdir(exist_ok=True,parents=True)
 if args.download:step('dandi47','OF','CPFE','MOF','EOF')
 if len(list(local.glob('*.nwb')))!=201:raise SystemExit('Se necesitan los 201 archivos NWB y los metadatos. Consulte la opción --download.')
 step('ca1_ventanas',local,dest)
 step('ca1_continuas',local,dest)
 step('ca1_certificado',dest)
 step('ca1_testigos',local,dest)
 if not args.only_counts:
  step('ca1_leer','OF','CPFE')
  for name in ['mapas','contexto','inicio','pruebas','giro','csens','caidas','retorno','senal','vecinos','nulo','dec','precision','equilibra','compara','dec_nulo','aporte','aporte_nulo','aporte_perfil']:step('ca1_'+name)
 print('Segundos',round(time.time()-t0,1))
if __name__=='__main__':run()
