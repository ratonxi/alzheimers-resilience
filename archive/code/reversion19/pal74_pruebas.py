"""Independent arithmetic and no-content controls, including artificial episodic examples."""
from pal74_doble import *
import math
REF=D/'esperado'if '--archivo'in sys.argv else R
def grab(n,**filters):
 r=pd.read_csv(REF/('pal74_'+n+'.tsv'),sep='\t',low_memory=False)
 for k,v in filters.items():r=r[r[k]==v]
 assert len(r)==1,(n,filters,len(r))
 return r.iloc[0]
def toy():
 for p in ORDERS:
  z=np.eye(6,dtype=int)[p]
  w=np.eye(6,dtype=int)[np.argsort(p)]
  assert np.all(z@w==np.eye(6))
  q=(np.arange(6)[:,None]%2==p[None,:]%2).astype(int)
  assert grade(q)['puntos'].mean()==.8 and grade(q)['puntos'][MATCH].mean()==.5
  ctl=compute(z)
  assert ctl['maximo']==6 and ctl['opciones']==6 and ctl['nulo']==1
 for m in (np.zeros((6,6),int),np.ones((6,1),int)@np.eye(6,dtype=int)[:1]):
  assert grade(m)['puntos'].mean()==.5 and compute(m)['maximo']==compute(m)['dos']==0
 assert compute(np.eye(6,dtype=int))['dos']==6
 a=np.eye(6,dtype=int)[[2,1,0,3,4,5]]
 assert grade(a)['dos_invertidas'][MATCH].sum()==1 and compute(a)['dos']==3
 # enumerate all possible output triplets, including omissions, for one parity class
 for seq in itertools.product(range(-1,6),repeat=3):
  b=np.zeros((6,6),int)
  for i,q in enumerate(seq):
   if q>=0:b[2*i,q]=1
  c=compute(b)
  assert 0<=c['dos']<=c['maximo']<=c['opciones']<=3
  expected=0
  for cat in itertools.permutations([0,2,4]):
   correct=sum(y==s for y,s in zip(cat,seq))
   expected+=math.comb(correct,2)
  assert expected==c['opciones']
 assert len(ORDERS)==36 and len({tuple(x)for x in ORDERS})==36
def known():
 a=grab('calidad',coleccion='ds005059',tipo='conducta')
 assert (a.personas_validas,a.validas,a.estudio_anticipa,a.vocales_anotadas)==(71,3251,10274,10274)
 assert not any([a.diferente_indice_pregunta,a.diferente_indice_estudio,a.posiciones_no_alternas])
 q=grab('duplicada',tipo='events')
 assert (q.duplicadas,q.filas,q.excepciones_lista,q.muestras,q.inicios,q.respuestas)==(1,2081,174,0,0,0)
 def cmp(code,par='misma'):
  return grab('asociacion',poblacion='PAL1',lectura=code,paridad=par,medida='puntos')
 assert math.isclose(cmp('solo_paridad','todas').media,.8) and cmp('solo_paridad').media==.5
 assert cmp('anotada').superan==71 and cmp('anotada').pares==19506
 for group,n,k,j in [('todas',19506,4615,4656),('unica',19356,4572,4612),('sin_dos',19206,4529,4568)]:
  a=grab('sin_repetir',tratamiento=group,medida='dos');b=grab('recuerdo_control',tratamiento=group)
  assert a.total==b.dos==k and a.denominador==b.pares==n and b.opciones==j and math.isclose(b.nulo*6,j)
 assert grab('doble',poblacion='PAL1',lectura='reloj',medida='dos').numerador==4537
 a=grab('interferencia',tratamiento='unica',voz='anotada',inversa=False,umbral=10,metodo='nulo',corte='todas')
 assert (a.n,a.efectos,a.personas)==(7963,14,35)
 b=grab('interferencia',tratamiento='unica',voz='anotada',inversa=False,umbral=10,metodo='intra_sesion',corte='total')
 assert b.personas==0
 t=grab('nulos_voz',lectura='anotada_anterior',subgrupo='todo',control='todas')
 assert math.isclose(t.esperado,a.esperado) and t.personas_con_error==9
 r=grab('rotacion',lectura='anotada_anterior',subgrupo='todas')
 assert r.k==14 and r.personas_con_error==9
 p=grab('futuro',voz='anotada',metodo='n')
 assert p.anterior==14 and p.posterior==3
 print('Aritmética, permutaciones, pruebas sin memoria, anotaciones y resultados controlados.')
if __name__=='__main__':toy();known()
