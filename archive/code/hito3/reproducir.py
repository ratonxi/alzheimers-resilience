import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
from analisis import main
from paneles import molecular
from hipocampo import hip,loth
from concordancia import concordance
from parejas import pairs
from control import control
from informe import make
if __name__=='__main__':
 main();molecular();hip();loth();concordance();pairs();control();make()
 print('Informe reconstruido.')
