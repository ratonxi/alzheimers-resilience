import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
from tarea import aucres
from evolucion import longitudinal
from validar import transfer
from parciales import analiza
from contrastes import post,repeat,pairs
from detalle import detail
from parejas import matching
from control import verify
from informe import make
if __name__=='__main__':
 for lote in ['','tercera','validacion']:aucres(lote)
 longitudinal();post();repeat();pairs();transfer();analiza();detail();matching()
 verify();make()
 print('Informe reconstruido.')
