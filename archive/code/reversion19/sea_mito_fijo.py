from sea_mito import *
from sea_panel2 import comb,MIXES
def resumen():
 tabs={n:{} for n in MIXES};ctrl=[]
 for stem in E4+I4:
  v,m=readraw(stem)
  for reg,method,q0,t in grouped(v,m):
   ok=(v['Brain Region']==reg)&v.method.eq(method)&~v.experiment_component_failed
   mixt,ct=comb(v.loc[ok],m)
   if ct.empty:continue
   ctrl.append(ct.assign(clase=stem,region=reg,tecnica=method))
   for key,(l,w,cpm) in mixt.items():
    q=q0.loc[l.index].copy()
    q[['n','suma_X']]=l
    q['prof']=np.log(q.suma_X/q.n)
    q['ln']=np.log(q.n)
    q['logtotal']=np.log(q.suma_X)
    z=np.log2(cpm.add(.5/(q.suma_X/1.e6),axis=0))
    y,_=panel_index(w,q,z,True)
    if key=='todos':
     yn,_=panel_index(t,q0,thin=True)
     assert np.allclose(y,yn.loc[y.index]) and q.index.equals(q0.index)
    tabs[key][stem,reg,method]=(q,y)
  print(stem,flush=True)
 save(pd.concat(ctrl,ignore_index=True),'sea_mito_supertipos')
 pieces=[]
 for how,tab0 in tabs.items():
  for full in [False,True]:
   t=compose(tab0)
   if full:
    t={k:(q[q.nclasses.eq(len(PAIRS[k[0]]))],u[q.nclasses.eq(len(PAIRS[k[0]]))]) for k,(q,u) in t.items() if k[0] in PAIRS and '-' not in k[1]}
    t=compose(t,groups=False)
   pieces.append(fit_panel(t,small=True).assign(mezcla=how,completos=full))
 r=pd.concat(pieces,ignore_index=True)
 def index0(u):return u.set_index('clase region tecnica rasgo modelo senal'.split()).sort_index()
 large=tab('sea_mito_asociaciones')
 small=index0(r.loc[r.mezcla.eq('todos')&~r.completos]);j=index0(large).loc[small.index]
 for nm in ['n','r','p','b','r_rangos','p_rangos']:
  assert np.allclose(small[nm],j[nm],equal_nan=True,atol=1.e-7),nm
 save(r,'sea_mito_fijo')
 a,b=leading(r)
 print(report(r[(a|b)&r.mezcla.isin(['mismos','fijos'])&~r.completos],'clase region mezcla rasgo n r p r_rangos p_rangos',4))
if __name__=='__main__':resumen()
