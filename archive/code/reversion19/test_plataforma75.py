"""Pruebas deterministas sin conexión. No abren expedientes ni requieren una GPU."""
from pathlib import Path
import itertools,unittest,os
from fractions import Fraction
import numpy as np,pandas as pd
from plataforma75.bbb.contrato import validate_input,reduce_labels,ABC,PRED,identity,attach,composite,finish
from plataforma75.bbb.prepare_datasets import OBJETIVOS
from plataforma75.evidence.reglas import scenarios
from plataforma75.evidence.consolidar import aligned,one_key
from plataforma75.evidence.inventario import live
from plataforma75.comparar import OLD,agreement
from plataforma75.vcell.round7_granin_dcv_vs_ssv_dissection import SOURCE,from_sheet,exact,holm
from plataforma75.vcell.seattle import nonzero_values
from plataforma75.circuit.round7_fast_gaba_vs_peptidergic_dcv_circuit import classify,sequential
from plataforma75.circuit.tareas import windows,specs,tasks
D=Path(__file__).parent

class Evidence(unittest.TestCase):
 def setUp(self):
  self.frame=pd.DataFrame({'entrada':['O','C'], 'fila':[1,2], 'ronda':[1,1]})
  self.z=pd.DataFrame(dict(bbb_domain_flag=['small_molecule_in_domain']*2,pred_p_bbb=[.99,.1],pred_logbb=[1.,-2.],
            pred_kpuu=[2.,.01],cns_mpo=[5.,5.]))
  self.h=pd.DataFrame(dict(pains_alerts=[0,0],brenk_alerts=[0,0],sa_score=[3.,3.],best_potency_nm=[50.,50.],
     verified_human_csf_kpuu_override=[False,True],passes_r5_cns_medchem_gate=[False,True]))
 def test_nombre_activo(self):
  self.assertEqual('pred_p_pgp_inhibition',PRED)
  self.assertNotIn(OLD,OBJETIVOS.values())
  self.assertTrue(live(D/'plataforma75'))
 def test_impide_arrastrar_columnas(self):
  validate_input(self.frame,'entrada')
  for bad in (OLD,'PROB_PGP','P_Pgp','pred_p_pgp','PGP_DDI','verified_human_csf_kpuu_override','is_cns_penetrant',
     'p_pgp_efflux','r7_verdict','pred_p_pgp_inhibition','pgp_competition_flag','bbb_composite_score','acumulacion'):
   with self.subTest(bad=bad),self.assertRaises(ValueError):validate_input(self.frame.assign(**{bad:0}),'entrada')
  with self.assertRaises(ValueError):validate_input(self.frame.assign(fila=1),'entrada')
  with self.assertRaises(ValueError):validate_input(self.frame.assign(is_small_molecule='False'),'entrada')
 def test_ningun_veto_residual(self):
  for i,val in itertools.product((1,2,3,4,5,7),(0.,1.,np.nan)):
   fake=self.z.assign(**{PRED:val,PRED+'_raw':1-val})
   base=scenarios(i,self.z,self.h);out=scenarios(i,fake,self.h)
   pd.testing.assert_frame_equal(base,out,check_exact=True)
   pd.testing.assert_series_equal(composite(fake),composite(self.z),check_exact=True)
   self.assertEqual(out.sin_excepciones.tolist(),[True,False])
   self.assertEqual(out.sin_veto_aislado.tolist(),[True,i==2])
 def test_limites(self):
  z=self.z.copy()
  for k,val in (('pred_p_bbb',1.001),('pred_kpuu',0.),('pred_kpuu',np.inf),('cns_mpo',7.0)):
   with self.assertRaises(ValueError):composite(z.assign(**{k:val}))
  self.assertTrue(composite(z.assign(pred_p_bbb=np.nan)).isna().all())
  self.assertTrue(composite(z.assign(bbb_domain_flag='fuera')).isna().all())
 def test_forma_y_dominio(self):
  d=self.frame.assign(bbb_clean_smiles=['[Li+]','C'],bbb_valid_mol=True,bbb_mw_clean=21.,cns_mpo=3.,**{PRED:.5})
  d['entrada']=['[Li+]','C.O']
  for name in ('pred_p_bbb','pred_kpuu','pred_log10_kpuu','pred_logbb'):d[name+'_raw']=.7
  a=finish(d,'entrada')
  self.assertEqual(a.revisar_forma_quimica.tolist(),[False,True])
  self.assertTrue(a.loc[0,[PRED,'bbb_composite_score','pred_kpuu','pred_p_bbb']].isna().all())
  self.assertEqual(a.loc[0,PRED+'_raw'],.5)
  with self.assertRaises(ValueError):finish(d.assign(pred_logbb_raw=np.inf),'entrada')
 def test_medidas_y_conflictos(self):
  f=pd.DataFrame({'clave':['A','A','B'],'fuente':['x','y','x'],'hoja':['S1','S2','S2'],
    'Pgp_substrate':[1.,0.,0.],'Pgp_inhibitor':[0.,0.,1.],'BCRP_substrate':[1.,1.,np.nan],
    'BCRP_inhibitor':[0.,1.,np.nan]})
  g=reduce_labels(f)
  t=pd.DataFrame({'clave_entrada':['A','B','Z'],'clave_modelo':['A','A','B']})
  x=attach(t,g)
  self.assertEqual(x.ABCB1_sustrato.tolist(),['CONFLICTO','NEGATIVO','UNKNOWN'])
  self.assertEqual(x.ABCB1_inhibe.tolist(),['NEGATIVO','POSITIVO','UNKNOWN'])
  self.assertEqual(x.ABCG2_sustrato.tolist(),['POSITIVO','UNKNOWN','UNKNOWN'])
  self.assertEqual(x.medicion_exposicion_cerebral_humana.unique().tolist(),['UNKNOWN'])
  self.assertEqual(x.ABCG2_inhibe.tolist(),['CONFLICTO','UNKNOWN','UNKNOWN'])
  g.loc['A','fuente_ABCB1_sustrato']='inventado'
  with self.assertRaises(ValueError):attach(t,g)
  f.loc[0,'Pgp_substrate']=2
  with self.assertRaises(ValueError):reduce_labels(f)
 def test_vacios(self):
  for bad in (None,pd.NA,np.nan,'',' ','esto no es una estructura','[]','[]XYZ'):
   self.assertIsNone(identity(bad))
  self.assertIsNotNone(identity('O'))
 def test_comparar_ausentes(self):
  x=self.z.assign(**{PRED:[.4,np.nan],PRED+'_raw':[.4,np.nan]})
  for k in ('pred_p_bbb','pred_log10_kpuu','pred_logbb'):x[k+'_raw']=.3
  y=x.rename(columns={PRED:OLD})
  u,err,bad=agreement(y,x,2);self.assertEqual(int(sum(bad)),0)
  self.assertEqual(int(u[0]['ambas_vacias']),1)
  y[OLD]=[.4,.2]
  u,err,bad=agreement(y,x,2);self.assertEqual(int(sum(bad)),1)
  self.assertEqual(int(u[0]['distinta_presencia']),1)
 def test_casos_ausentes_en_motor(self):
  from plataforma75.bbb.score_local import score_dataframe_local
  y=pd.DataFrame({'entrada':[None,pd.NA,np.nan,'',' ','esto no es una estructura','[]','[]XYZ']})
  x=score_dataframe_local(y,'entrada',D/'no_hay_pesos')
  self.assertTrue(x.bbb_domain_flag.eq('invalid_structure').all())
  self.assertTrue(x[[PRED,'bbb_composite_score','pred_kpuu']].isna().all().all())
  self.assertTrue(x.estado_transporte.eq('UNKNOWN').all())


class Molecules(unittest.TestCase):
 def test_doble_transformacion(self):
  raw=np.array([1.,10.,1.]);lib=np.array([2600,10000,46000])
  x=np.log1p(raw*10000./lib)
  self.assertEqual(nonzero_values(raw,x,lib)[1],0.)
  for bad in (raw,np.log1p(10000.*x/lib),x+1e-4):
   with self.assertRaises(ValueError):nonzero_values(raw,bad,lib)
  with self.assertRaises(ValueError):nonzero_values(x,x,lib)
 def test_hojas(self):
  self.assertEqual({k:v[0]for k,v in SOURCE.items()},{'S2':'insoluble','S3':'insoluble','S5':'sinaptosomas_F4','S6':'sinaptosomas_F3'})
  with self.assertRaises(ValueError):from_sheet('S2',b'datos cambiados')
  with self.assertRaises(ValueError):from_sheet('S4',b'')
 def test_permuta_etiquetas(self):
  x=np.array([1.,2.,3.,5.,4.,6.,7.,8.])[:,None]
  m=np.arange(len(x))>=4
  y=np.hstack((x,-x))
  p,n=exact(y,m)
  reference=[]
  for j in itertools.combinations(range(8),4):
   b=np.isin(np.arange(8),j)
   reference.append(abs(x[b].mean()-x[~b].mean())>=abs(x[m].mean()-x[~m].mean()))
  self.assertEqual(n,len(reference))
  np.testing.assert_array_equal(p,[np.mean(reference)]*2)
  np.testing.assert_allclose(holm([.1,.001,.02]),[.1,.003,.04])
 def test_hoja_cambiada_en_archivo_real(self):
  from zipfile import ZipFile
  import hashlib
  for key in ('fuentes','sources'):
   p=D/key/'pr5c01160_si_002.zip'
   if p.is_file():break
  if not p.is_file():self.skipTest('Se necesita el suplemento de Elmkvist')
  with ZipFile(p)as z:
   for good,other in [('S2','S6'),('S6','S2'),('S5','S3'),('S3','S5')]:
    raw=z.read('Table '+good+'.xlsx')
    self.assertEqual(hashlib.sha256(raw).hexdigest(),SOURCE[good][3])
    with self.assertRaises(ValueError):from_sheet(other,raw)

class Circuit(unittest.TestCase):
 def test_empates_y_maximos(self):
  q=np.array([[1,0],[1000,0]])
  z,w,_=classify(q,q[::-1])
  self.assertEqual(z['auc'],.5)
  self.assertEqual(z['empates_entre_pistas'],4)
  z,_,_=classify(q,[[2,1],[4,0]])
  self.assertEqual((z['senuelo_unico'],z['tope_senuelo']),(2,1))
 def test_aritmetica_independiente(self):
  rng=np.random.default_rng(328)
  for n in (1,5,64):
   a=rng.integers(10,size=(n,8));b=rng.integers(10,size=(n,8))
   a[0]=0;b[-1]=0
   z,w,r=classify(a,b,target=1)
   def score(x,y):
    p=Fraction(int(x[1]),max(1,int(sum(x))))
    q=Fraction(int(max(y)),max(1,int(sum(y))))
    return float((p>q)+.5*(p==q))
   q=np.array([[score(x,y)for y in b]for x in a])
   np.testing.assert_array_equal(w,q)
   self.assertEqual(z['auc'],q.mean())
 def test_silencio(self):
  a=[[0,0],[2,0]];b=[[0,0],[3,0]]
  z,w,r=classify(a,b)
  np.testing.assert_array_equal(w,[[.5,0],[1,.5]])
  self.assertEqual((z['aciertos'],z['sin_pista'],z['sin_senuelo']),(1,1,1))
  self.assertTrue(np.isnan(classify([[0,0]],[[1,2]])[0]['auc_activos']))
 def test_entradas_invalidas(self):
  for bad in ([[1,-1]],[[.5,1.]],[],[[1]],np.array([[2**39,1]],dtype='uint64')):
   with self.assertRaises(ValueError):classify(bad,bad)
  with self.assertRaises(ValueError):classify([[1,0]],[[1,0],[1,1]])
  with self.assertRaises(ValueError):classify([[1,0]],[[1,0]],target=2)
 def test_dos_decisiones(self):
  a=[[0,1],[1,0],[1,1],[0,0]];b=[[2,0],[3,0],[0,1],[0,0]]
  z=sequential(a,b)
  self.assertEqual(z['ambas'].sum(),1)
  self.assertEqual(z['persevera'].sum(),1)
  self.assertEqual(z['retiene'].sum(),2)
  self.assertEqual(z['cambio_silencio'].sum(),1)
  self.assertEqual(z['cambio_empate'].sum(),1)
 def test_ventanas_y_cruce(self):
  self.assertEqual(len(tasks()),20)
  for m in ['delay','sust','par','unica']:
   z=windows(m)
   self.assertEqual(z[0],('antes',0,1200))
   self.assertTrue(all(x[2]<=y[1] for x,y in zip(z,z[1:])))
  self.assertEqual(windows('par')[-1],('tarde2',18400,21600))
  s=specs()
  self.assertEqual(s['fusion130_q070_t20']['fus'],1.3)
  self.assertEqual(s['fusion130_q070_t20']['rph3a_scale'],1.)
  self.assertEqual(s['posterior130_q070_t20']['fus'],1.)
  self.assertEqual(s['posterior130_q070_t20']['Q'],.7)
if __name__=='__main__':unittest.main()
