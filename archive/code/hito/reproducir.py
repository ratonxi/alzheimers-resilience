"""Análisis local. Usa solo las entradas reducidas de este paquete."""
import os
for v in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[v]='1'
from parejas import save
from modelos import withcv
from externa import validar
from explorar import co,genes
from sensibilidad import matched,check
from comparabilidad import limites,strata
from contraste import comparar_msbb,detalle
from azar import comparar
from informe import crear
if __name__=='__main__':
 for f in [save,withcv,validar,co,genes,matched,check,limites,strata,comparar_msbb,detalle,comparar,crear]:
  print(f.__name__,flush=True)
  f()
 print('Informe y resultados preparados.')
