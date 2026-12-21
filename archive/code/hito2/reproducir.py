from principal import direct,primary
from sensibilidad import sens,separate
from pares import pairing
from exploratorio import controls,others
from local import local,regions
from frontal import frontal,adicionales
from anidada import nested
from permutaciones import correction
from datos import a,qcols,core,other
from informe import reporte
if __name__=='__main__':
 for f in [direct,primary,sens,separate,pairing,controls,others,local,regions,frontal,adicionales,nested,correction]:
  print(f.__name__,flush=True)
  f()
 nested(a,qcols,core+other,'_regiones')
 reporte()
 print('Informe y tablas generados.')
