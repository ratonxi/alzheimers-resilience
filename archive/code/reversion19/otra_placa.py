from itg_local import *
from receptores import mat
from collections import defaultdict
MEASURE={'TMEM30A':'Q9NV96','ATP8A1':'Q9Y2Q0','RPH3A':'Q9Y2J0','SEPT5':'Q99719','STX1A':'Q16623','SYN1':'P17600',
 'SYN2':'Q92777','SYT1':'P21579','STXBP1':'P61764','VGF':'O15240','PLD3':'Q8IV08','ATG9A':'Q7Z3C6','APP':'P05067','MAPT':'P10636','SYP':'P08247','LAMP1':'P11279'}
def attested(c,x,expected,test,src):
 ok=np.isfinite(x)&np.isfinite(expected)
 diff=np.abs(x[ok]-expected[ok])
 return dict(fuente=src,grupo=c,valor=test,n=len(x),m=ok.sum(),acuerdos=(diff<1.e-5).sum(),
          mediana=np.nanmedian(diff) if len(diff) else None,max_error=np.nanmax(diff) if len(diff) else None,
          r=np.corrcoef(x[ok],expected[ok])[0,1] if ok.sum()>1 else None)
def eo25():
 a=mat(10,3,'11742868')
 df=pd.DataFrame(a[2:],columns=a[1])
 assert len(df)==1995 and df['Uniprot ID'].is_unique
 y=df.iloc[:,3:143].apply(pd.to_numeric,errors='coerce')
 z=mat(10,4,'11742868');zz=pd.DataFrame(z[2:],columns=z[1])
 y2=zz.iloc[:,3:143].apply(pd.to_numeric,errors='coerce')
 u=y2.set_axis(zz['Uniprot ID'],axis=0).loc[df['Uniprot ID'],y.columns].to_numpy()
 assert np.allclose(y.values,u,equal_nan=True)
 ann=pd.DataFrame({'uniprot':df['Uniprot ID'],'gen':protein_name(df['Gene ID'])})
 d=[];p=[];np0=[];checks=[]
 for num,k in enumerate(['DS','EOAD','LOAD','Control']):
  h=y[[k+'_'+str(i)+' Non-plaque' for i in range(1,21)]].T.reset_index(drop=True)
  if k=='Control':
   q=h.copy()*np.nan
  else:
   q=y[[k+'_'+str(i)+' Plaque' for i in range(1,21)]].T.reset_index(drop=True)
   delta=q-h
   raw=df.iloc[:,143+6*num:147+6*num].apply(pd.to_numeric,errors='coerce')
   t=delta.mean()/delta.sem()
   for v,pub,label in [(delta.mean(),raw.iloc[:,2],'diferencia'),(t,raw.iloc[:,3],'t')]:
    checks.append(attested(k,v,pub,label,'2025'))
  d+=[k]*len(q);p.append(q);np0.append(h)
 return np.array(d),pd.concat(p,ignore_index=True),pd.concat(np0,ignore_index=True),ann,checks
def eo22():
 t=mat(1,0,'9008934');u=mat(1,1,'9008934')
 df=pd.DataFrame(t[5:],columns=t[4]);ref=pd.DataFrame(u[5:],columns=u[4])
 assert df['Uniprot ID'].is_unique and ref['Uniprot ID'].is_unique
 assert set(df['Uniprot ID'])-set(ref['Uniprot ID'])=={''} and set(ref['Uniprot ID'])-set(df['Uniprot ID'])=={'AmyloidBeta'}
 df=df[df['Uniprot ID'].ne('')].reset_index(drop=True)
 ref=ref.set_index('Uniprot ID').loc[df['Uniprot ID']].reset_index(drop=True).apply(pd.to_numeric,errors='coerce')
 ann=pd.DataFrame({'uniprot':df['Uniprot ID'],'gen':protein_name(df['Majority Gene ID'])})
 d=[];p=[];np0=[];checks=[]
 for k in ['DS','eoAD']:
  real=[];impute=[]
  for spot in ['p','np']:
   fields=[f'{k}_{spot}_{x:02d}' for x in range(1,6)]
   q=ref[fields].T.reset_index(drop=True)
   fake=df[fields].apply(pd.to_numeric,errors='coerce').T.reset_index(drop=True)
   sel=q.notna()
   assert np.nanmax(abs((fake-q).where(sel)))<1.e-4
   checks.append(attested(k,q.to_numpy(),fake.to_numpy(),'reales_'+spot,'2022'))
   real.append(q);impute.append(fake)
  delta=impute[0]-impute[1]
  tags=[s for s in df if s.lower().startswith('difference') and k.lower() in s.lower()]
  if len(tags)==1:checks.append(attested(k,delta.mean(),pd.to_numeric(df[tags[0]],errors='coerce'),'diferencia_imputada','2022'))
  d+=[k.upper()]*5;p.append(real[0]);np0.append(real[1])
 return np.array(d),pd.concat(p,ignore_index=True),pd.concat(np0,ignore_index=True),ann,checks
def score_ext(t,ann):
 g=pd.DataFrame(index=t.index);log=[]
 for gen,un in MEASURE.items():
  jj=ann.index[ann.uniprot.eq(un)]
  if not len(jj):jj=ann.index[ann.gen.eq(gen)]
  if len(jj)!=1:continue
  j=jj[0];g[gen]=t[j]
  log.append(dict(gen=gen,seleccion=ann.at[j,'uniprot'],deseada=un,identica=int(ann.at[j,'uniprot']==un),anotacion=ann.at[j,'gen'],disponibles=g[gen].count()))
 for key,genes in [('flip',['TMEM30A','ATP8A1']),('PRE',REFC['PRE']),('liberacion',['RPH3A','SEPT5','STX1A'])]:
  if set(genes)<=set(g.columns):g[key]=g[genes].mean(axis=1,skipna=False)
 for v,k,j in [('R_flip','flip','PRE'),('lib_flip','liberacion','flip'),('lib_PRE','liberacion','PRE'),('razon_flip','TMEM30A','ATP8A1'),
                ('F1','TMEM30A','PRE'),('F2','ATP8A1','PRE')]:
  if k in g and j in g:g[v]=g[k]-g[j]
 return g,log
def main():
 results=[];checks=[];cv=[]
 for src,load in [('2025',eo25),('2022',eo22)]:
  labels,a,b,ann,ok=load();checks+=ok
  if src=='2025':
   assert all(i['acuerdos']/i['m']>.995 and i['r']>.9999 for i in ok),ok[:2]
  sel=(labels!='Control')
  v,j=score_ext((a-b).loc[sel],ann)
  cv.extend(dict(fuente=src,**r) for r in j)
  for key in list(dict.fromkeys(labels[sel].tolist()))+['conjunto']:
   for name in v:
    sig=v[name] if key=='conjunto' else v[name].loc[labels[sel]==key]
    r=center(sig)
    if r:results.append(dict(fuente=src,grupo=key,senal=name,**r,**scale(r,np.log(2))))
  print(src,len(v),len(j),v.count().to_dict(),flush=True)
 g=pd.DataFrame(results)
 q=g[g.fuente.eq('2025')&g.senal.isin(KEYS_ITG)].copy()
 for comb in [True,False]:
  ix=q.grupo.eq('conjunto')==comb
  k=2 if comb else 6
  assert ix.sum()<=k
  for pv in ['p','p_signos']:q.loc[ix,'holm_'+pv]=holm(q.loc[ix,pv].tolist()+[1.]*(k-ix.sum()))[:ix.sum()]
 save(g,'externa_placa');save(q,'externa_principal');save(checks,'externa_audit');save(cv,'externa_mapa')
 print(report(q,'senal grupo n cambio cambio_li cambio_ls mas p holm_p p_signos holm_p_signos',6))
 print(g[g.fuente.eq('2025')].pivot(index='senal',columns='grupo',values='cambio').round(2).to_string())
if __name__=='__main__':main()
