"""Pruebas sin originales y sin descargas. python -m unittest -v r71_probar"""
import unittest
from r71_nucleo import *
def example():
 return pd.DataFrame({'bbb_domain_flag':['small_molecule_in_domain','outside','small_molecule_in_domain'],
    OLD:[.98,.02,np.nan],'pred_p_bbb':[.7,.9,np.nan],'pred_kpuu':[.3,.8,.25],'cns_mpo':[4.,5.,4.],
    'bbb_composite_score':[.1,.1,.1],'is_clean_cns_lead':[False,True,True]})
class TestR71(unittest.TestCase):
 def test_bomba(self):
  d=example();z=bbb(d)
  self.assertNotIn(OLD,z);self.assertNotIn('is_clean_cns_lead',z);self.assertNotIn('bbb_composite_score',z)
  self.assertEqual(z[NEW].iat[0],.98)
  self.assertTrue(z[LABS].eq('UNKNOWN').all().all())
  self.assertTrue(z.exposicion_humana_verificada_aqui.eq('UNKNOWN').all())
  self.assertTrue(z.bbb_indice_recalculado.isna().tolist()==[False,True,True])
  self.assertIn(OLD,d)
 def test_ningun_veto(self):
  x=example();a=bbb(x).drop(columns=[NEW])
  for v in [0.,.75,1.,np.nan]:pd.testing.assert_frame_equal(a,bbb(x.assign(**{OLD:v})).drop(columns=[NEW]))
 def test_procedencia(self):
  x=example()
  for v in [.95,'POSITIVO','NEGATIVO','CONFLICTO']:
   with self.assertRaises(ValueError):bbb(x.assign(ABCG2_sustrato=v))
  y=bbb(x.assign(ABCG2_sustrato='NEGATIVO',fuente_ABCG2_sustrato='Documento concreto'))
  self.assertTrue(y.ABCB1_sustrato.eq('UNKNOWN').all())
  self.assertTrue(y.ABCG2_sustrato.eq('NEGATIVO').all())
  with self.assertRaises(ValueError):bbb(x.assign(**{NEW:.81}))
 def test_muestras(self):
  rng=np.random.default_rng(393861)
  names=list(UNIPROT.values());values=rng.normal(size=(len(names),10))
  case=np.arange(10)>=5
  for k,v in zip(('S2','S3','S5','S6'),('insoluble','insoluble','sinaptosomas_F4','sinaptosomas_F3')):
   self.assertTrue(elmkvist(k,names,values,case).fraccion.eq(v).all())
  with self.assertRaises(ValueError):elmkvist('S6',names[1:],values[1:],case)
  with self.assertRaises(ValueError):elmkvist('S5',names[:-1]+[names[0]],values,case)
  with self.assertRaises(ValueError):elmkvist('S1',names,values,case)
 def test_referencia_interna(self):
  rng=np.random.default_rng(123)
  names=list(UNIPROT.values());values=rng.normal(size=(len(names),10));case=np.arange(10)>=5
  a=elmkvist('S5',names,values,case);b=elmkvist('S5',names,values+np.arange(10),case)
  np.testing.assert_allclose(a.log2[a.referencia!='ninguna'],b.log2[b.referencia!='ninguna'],rtol=0,atol=1.e-12)
  self.assertGreater(abs(a.log2.iloc[0]-b.log2.iloc[0]),4)
 def test_empates(self):
  a=np.array([[8,0],[4,0]]);b=np.array([[1,0],[0,2]])
  self.assertEqual(exact(a,b)['auc'],.5)
  self.assertEqual(exact(a,b)['empates_entre_pistas'],4)
  self.assertEqual(exact(a*999,b)['auc'],.5)
  self.assertEqual(exact(np.array([[2,1]]),np.array([[2,4]]))['auc'],.5)
  self.assertEqual(exact(np.array([[3,1]]),np.array([[2,4]]))['auc'],1.)
 def test_silencio(self):
  z=np.zeros((3,8),int)
  self.assertEqual(exact(z,z)['auc'],.5);self.assertIsNone(exact(z,z)['auc_activos'])
  self.assertEqual(exact(z,z)['aciertos'],0)
  self.assertEqual(second(z,z)['puntuacion'],0.)
  self.assertEqual(second(z+1,z+1)['puntuacion'],0.)
 def test_pistas(self):
  a=np.array([[0,1],[0,7],[0,0],[2,1]]);b=np.array([[4,0],[8,0],[1,1],[0,2]])
  self.assertEqual(second(a,b)['ambas'],2)
  self.assertEqual(second(a,b)['sin_respuesta_valida'],1)
  self.assertEqual(second(a,b)['puntuacion'],.5)
  with self.assertRaises(ValueError):second(a,b[:-1])
  with self.assertRaises(ValueError):exact(a*1.,b)
  with self.assertRaises(ValueError):exact(a-2,b)
  with self.assertRaises(ValueError):exact(a*1000000000,b)
if __name__=='__main__':unittest.main()
