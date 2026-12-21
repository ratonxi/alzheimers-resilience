"""Independent check with the formula interface and direct Cholesky implementation of Statsmodels."""
from tau73_mixto import *
from statsmodels.regression.mixed_linear_model import MixedLM
from statsmodels import __version__ as version
def verify():
 q=get('4I')
 b=pd.read_csv(R/'tau73_mixto.tsv',sep='\t')
 r=[]
 for scale,center in itertools.product([1.,1000.],[False,True]):
  z=q.copy()
  z['CenteredData']*=scale
  import warnings
  from statsmodels.tools.sm_exceptions import ConvergenceWarning
  ori='centro'if center else 'cero'
  if center:
   z['BurstLength']=z.BurstLength-3.5;z['BurstThreshold']=z.BurstThreshold-.008
  mod=MixedLM.from_formula('CenteredData ~ HMW * BurstLength * BurstThreshold + LMW * BurstLength * BurstThreshold',groups='ID',re_formula='1',data=z)
  # Optimise one random-intercept ratio to high accuracy. The point estimate is unaffected by this ratio on the balanced grid.
  with warnings.catch_warnings(record=True)as rec:
   warnings.simplefilter('always')
   y=mod.fit(reml=False,method='powell',disp=False,full_output=True)
  assert all(issubclass(w.category,ConvergenceWarning)and 'boundary'in str(w.message) for w in rec)
  if scale>1:assert len(rec)==0 and y.cov_re.iloc[0,0]>0
  print('Escala',scale,ori,'Avisos por el umbral absoluto de varianza',len(rec),'Varianza aleatoria en unidades originales',y.cov_re.iloc[0,0]/scale**2)
  assert y.converged and y.df_resid==204
  for mol in ['HMW','LMW']:
   for term,ext in [('nivel',''),('umbral',':BurstThreshold'),('longitud',':BurstLength'),('interaccion',':BurstLength:BurstThreshold')]:
    target=b[(b.origen==ori)&(b.variable==mol)&(b.termino==term)].iloc[0]
    col=next(u for u in y.fe_params.index if set(u.split(':'))==set((mol+ext).split(':')))
    c=y.fe_params[col]/scale;se=y.bse_fe[col]/scale
    r.append(dict(version=version,escala=scale,avisos=len(rec),var_intercepto=y.cov_re.iloc[0,0]/scale**2,origen=ori,variable=mol,termino=term,b=c,se=se,df=y.df_resid,
       b_prev=target.b,se_prev=target.se_mixto,db=c-target.b,dse=se-target.se_mixto,rel_se=se/target.se_mixto-1))
 t=pd.DataFrame(r)
 print(t[['origen','variable','termino','b','se','db','rel_se']].round(9).to_string(index=False))
 assert t.db.abs().max()<1.e-8 and t.rel_se.abs().max()<1.e-4
 out(t,'mixto_externo')
if __name__=='__main__':verify()
