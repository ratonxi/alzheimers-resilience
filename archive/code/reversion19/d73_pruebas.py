"""Aggregate integrity and synthetic unit tests. No network access or file writes."""
from d73_base import *
from d73_rafagas import score
from d73_cuenta import compute,counts,corr_per_trial
from d73_controles import contrast
from d73_repeticion import split_balanced
from d73_dispersion import conditions
from fractions import Fraction
def inside():
 rng=np.random.default_rng(99)
 levels=np.repeat([1,2,3,4,5],[11,8,7,9,13])
 totals=rng.integers(0,5,(len(levels),100))
 totals[:,:3]=np.array([0,1,3])
 top=exacttop(totals/.6,levels)
 for j in range(100):
  fractions=[Fraction(int(totals[levels==k,j].sum()),int(sum(levels==k)))for k in range(1,6)]
  assert np.array_equal(top[:,j],[x==max(fractions)for x in fractions])
 assert top[:,:3].all()
 assert np.array_equal(split_balanced(levels,5,11),split_balanced(levels,5,11))
 assert np.allclose(adjust([.12,.01,.03,.20]),[.24,.04,.09,.24])
 assert np.isclose(sign_p([1,2,3,4]),.125)
 assert np.isclose(sign_p([0,0]),1.)
 a=counts([np.array([0.,.1,.2,.3]),np.array([.1,.2,.25,.3,.4])],np.array([0.]),.1,.3)
 assert np.array_equal(a,[[2,3]])
 cat=np.repeat(np.arange(5),10);tt=np.arange(len(cat));t2=rng.permutation(tt)
 x=rng.integers(0,2,len(cat));z=rng.integers(0,2,len(cat));e=rng.normal(size=len(cat))
 y=e+.8*x+.3*z+cat
 design=np.column_stack([x,np.eye(5)[cat],tt,t2])
 assert np.isclose(np.linalg.lstsq(design,y,rcond=None)[0][0],compute(y,x,cat,tt,t2,'linear'))
 assert np.isclose(np.linalg.lstsq(np.c_[design[:,:6],z],y,rcond=None)[0][0],contrast(y,x,cat,z)['b'])
 d=pd.DataFrame(dict(indice=tt,carga=1,prueba=0,clase=cat,acierto=x))
 u=pd.concat([d.assign(ix=tt,unidad=i,r10=rng.integers(0,2,len(tt)),eventos=2)for i in range(3)],ignore_index=True)
 v,den,cells=conditions(u,d)
 for j,k in enumerate(cells):
  s=u[u.unidad.eq(k)]
  slope=np.linalg.lstsq(np.column_stack([s.r10,np.eye(5)[cat]]),x,rcond=None)[0][0]
  assert np.isclose(slope,v[j]@x)
 assert np.isclose(score(u,extra=['clase'])['b'],np.average(v@x,weights=den))
 p=np.reshape(rng.normal(size=150),(50,3))
 r=corr_per_trial(p,cat)
 for j in range(50):
  w=p[(tt!=j)&(cat==cat[j])]
  b=(p[j]-w.mean(0))/np.maximum(w.std(0,ddof=1),1.)
  assert np.isclose(r[j],sum(b[i]*b[k]for i in range(3) for k in range(3)if i!=k)/6)
def outputs(root):
 def df(key):return pd.read_csv(root/('d73_'+key+'.tsv'),sep='\t',low_memory=False)
 a=df('calidad');b=df('integridad')
 assert a.eventos.sum()==54671 and a.ttl_distinto.sum()==a.error_sonda.sum()==0
 assert b.sesiones.sum()==154 and b.unidades.sum()==3716
 assert b.unidades_repetidas_min_20.sum()==66 and b.unidades_repetidas_en_bloque.sum()==55
 y=df('etiqueta04').iloc[0]
 assert y.repetida_1==4190 and y.repetida_0==0 and y.n_usar==8540 and y.ttl_respuesta_distinta==0
 assert abs(y.auc_1+y.auc_0-1)<1.e-12
 f=df('bloques04')
 assert f.compartidas.tolist()==[11,23,32] and f.interseccion_RR.sum()==0
 def test(key,cond,m,val):
  t=df(key).query(cond)
  assert len(t)==1 and t.iloc[0].personas==m and abs(t.iloc[0].media-val)<.00006,(key,cond)
 test('historia',"region=='hippocampus' and tipo=='base'and origen=='A'and tiempo=='C'and datos==1187",35,-.0500)
 for n,p,v in [(1187,32,-.35366),(469,14,-.52841)]:
  test('sonda',f"region=='hippocampus'and tipo=='interaccion' and tiempo=='sonda' and carga==0 and datos=={n}",p,v)
 test('demora04',"region=='hippocampus' and modo=='base' and tiempo=='sonda' and grupo=='incluidas'and muestra=='todos'",47,-.0502)
 for n,p,v in [(1187,33,.0049),(4,45,-.0130)]:
  test('rafagas_comparacion',f"region=='hippocampus' and tipo=='completa' and datos=={n}",p,v)
 test('cuenta',"region=='amygdala' and tipo=='cambio'and modelo=='mismo'and grupo=='completa'and datos==4",51,.00212)
 assert len(df('heterogeneidad'))==64
if __name__=='__main__':
 inside();outputs(D/'esperado'if '--archivo' in sys.argv else R)
 print('Pruebas numéricas y comprobaciones de tablas correctas')
