from arn_firma import *
from pathlib import Path
from scipy import stats
REF=['identidad','presinaptica','postsinaptica']
TARGETS=['NRN1','EEF1A2','DBT','I_IV_V','VGF','ATP8A1','cinco','once','S6','S11','ambas']
def run(src,dest):
 gs=humanlists(dest)
 comp=[];cov=[]
 for nm in ['estandar','cuantiles','solo_at','centrada']:
  x,y=initial(dest,src,nm)
  z,cs=indexvalues(x,included(x,dest),gs)
  val=z.loc[z.index.intersection(TARGETS)]
  anchors=z.loc[z.index.intersection(REF)].copy()
  assert len(anchors)==3 or (nm=='solo_at' and len(anchors)==2 and 'identidad' not in anchors.index)
  anchors.loc['referencia']=anchors.mean(axis=0)
  for key,series in anchors.iterrows():
   u=val.sub(series,axis=1)
   q=many(u,y,nm,'humano');q['referencia']=key
   comp.append(q)
  z.loc['referencia']=anchors.loc['referencia']
  edges=[('NRN1','EEF1A2'),('NRN1','I_IV_V'),('EEF1A2','I_IV_V'),('NRN1','DBT'),('EEF1A2','DBT'),('I_IV_V','DBT')]
  for i,j in edges:
   for label in ['cero','grupo','control','caso','referencia']:
    g=~y if label=='control' else y if label=='caso' else np.ones(len(y),bool)
    adj=[np.ones(len(y))]
    if label in ['grupo','referencia']:adj.append(y)
    if label=='referencia':adj.append(z.loc['referencia'].values)
    a=np.stack(adj,axis=1)[g]
    q=np.eye(g.sum())-a@np.linalg.pinv(a)
    for rank in [True,False]:
     v=z.loc[[i,j]].values[:,g]
     if rank:v=stats.rankdata(v,axis=1)
     e=v@q
     cov.append(dict(origen=nm,senal=i,otra=j,ajuste=label,orden=rank,n=len(a),r=np.corrcoef(e)[0,1]))
 d=pd.concat(comp,ignore_index=True)
 a=d.escala.eq('estandar')&d.senal.isin(['NRN1','EEF1A2'])&d.referencia.isin(REF)
 assert a.sum()==6
 d.loc[a,'holm6']=holm(d.loc[a,'perm']);d['q_todas']=stats.false_discovery_control(d.perm)
 write(d,dest/'arn_neuronas.tsv');write(cov,dest/'arn_cov.tsv')
 print(d.loc[a,'referencia senal b se omitir_min omitir_max p perm holm6'.split()].round(4).to_string(index=False))
 print(pd.DataFrame(cov).query("origen=='estandar' and orden==False").pivot(index=['senal','otra'],columns='ajuste',values='r').round(3))
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('directorio',type=Path);arg.add_argument('--out',type=Path,default=Path('resultados'))
 opt=arg.parse_args();run(opt.directorio,opt.out)
