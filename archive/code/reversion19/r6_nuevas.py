"""Prueba de transporte del panel de 102 contrastes a estudios humanos públicos."""
from r6_nuevas_lee import P,CONT,CLASSES
from base import *
from functools import lru_cache
import sys
W={'Sst':{0:1.},'Pvalb':{1:1.},'L23-IT':{9:1.},'I2-E':{0:.5,1:.5,9:-1.},'S-P':{0:1.,1:-1.}}
SEVEN=[('Sst','SST'),('Sst','VGF'),('Sst','NPTXR'),('Pvalb','VGF'),('Pvalb','NPPC'),('L23-IT','SYTL2'),('L23-IT','SLC25A29')]
GENES='''SST VGF SCG2 SCG3 NPTXR NTRK2 SLC32A1 GAD1 GAD2 NPPC NRN1 NPTX2 SYTL2 SLC25A29 NPAS4 EGR1 FOS ARC WWC1 SARM1 NAMPT NMNAT2 SHC3 FAM171B NRXN3 ADCY2 PVALB LHX6 PENK TAC1 CORT RELN CHRNA4 NPY ERBB4 GRIA4 ADCYAP1 PTPRN CPE PCSK1 PTPRN2 SNAP25 SYP SYT1 SLC17A7 CAMK2A RBFOX3 RBFOX1 MAP2 RPLP0 UBC PGK1 PPIA RPL13A RPL32 TBP GAPDH ACTB B2M HPRT1 TUBB3 ENO2 ATP5F1B HOMER1 NEFL SNCA BDNF DNAJB1 NPTX1 GRIN1 SYN1 SLC6A1 GABRA1 GABRG2 HSP90AB1 TDP43 TARDBP CHGA CHGB NOCT MACROD1'''.split()
@lru_cache(None)
def terms():
 a=tab('r6_pan_cuatro')
 t=a.loc[a.q_global.le(.05),['gen','clase','z','q_global','clasificadores','acuerdan']].reset_index(drop=True)
 assert len(t)==102 and t.gen.nunique()==90
 return t
def load(k,allg=False):
 q=pd.read_parquet(P/(k+'_pb.parquet'))
 with np.load(P/(k+'_pb.npz'))as f:
  x=pd.DataFrame(f['x'],columns=f['genes'])
 assert x.columns.is_unique and len(x)==len(q) and (x.sum(axis=1)<=q.lib).all()
 if not allg:x=x.loc[:,x.columns.isin(set(terms().gen)|set(GENES))]
 return q,x
def rowset(q,x,how,region,mode='autor',cut=10,groups=None,pc=.5):
 info={};idx=None
 for i in how:
  sel=q.modo.eq(mode)&q.clase.eq(i)&q.region.eq(region)&q.nuc.ge(cut)
  if groups is not None:sel&=q.dx.isin(groups)
  d=q[sel].copy()
  assert d.idp.is_unique
  a=x.loc[d.index].copy()
  d=d.set_index('idp');a.index=d.index
  idx=d.index if idx is None else idx.intersection(d.index)
  info[i]=d,a
 idx=idx.sort_values()
 d=info[next(iter(how))][0].loc[idx].copy()
 z={};low={}
 for j in ('nuc','lib','dep','genes','mt','prob','calidad','clase'):d=d.drop(columns=[j],errors='ignore')
 for i,(u,v)in info.items():
  b=u.loc[idx];v=v.loc[idx]
  assert np.array_equal(b.dx,d.dx)
  for j in ('nuc','dep','genes','mt','prob','calidad'):
   d[j+str(i)]=np.log2(b[j]) if j in ['nuc','dep','genes'] else b[j]
  z[i]=np.log2((v+pc)*1e6).sub(np.log2(b.lib+2*pc),axis=0)
  low[i]=v.median(axis=0)
 d['enfermo']=d.dx.eq('AD').astype(float)
 d['dep']=d[['dep'+str(i) for i in how]].mean(axis=1)
 d['celulas']=d[['nuc'+str(i) for i in how]].mean(axis=1)
 d['complejidad']=d[['genes'+str(i) for i in how]].mean(axis=1)
 d['mito']=d[['mt'+str(i) for i in how]].mean(axis=1)
 return d,z,low
def signals(z,low,terms0=None):
 s=(terms0 if terms0 is not None else terms()).copy()
 s=s[s.gen.isin(next(iter(z.values())).columns)&s.clase.map(lambda cl:set(W[cl])<=set(z))]
 scores={};med=[]
 for i,r in s.iterrows():
  scores[i]=np.sign(r.z)*sum(w*z[j][r.gen] for j,w in W[r.clase].items())
  med.append(min(low[j][r.gen] for j in W[r.clase]))
 y=pd.DataFrame(scores,index=next(iter(z.values())).index)
 s['minima']=med
 out={}
 for name,b in [('todos',s),('sin_clasificador',s[s.clasificadores==0]),('abundantes',s[s.minima>=10]),('cuatro',s[s.acuerdan==4])]+[(c,s[s.clase.eq(c)]) for c in W]:
  if len(b):out[name]=(y[b.index].mean(axis=1),len(b))
 return out,s,y
def adjust(t,how,model):
 cc=['edad','mujer']
 if model not in ['sin','edad_sexo']:
  for j,k in enumerate(sorted(set(t.lote))[1:]):
   t['l'+str(j)]=t.lote.eq(k).astype(float);cc+=['l'+str(j)]
 if model=='sin':return []
 if model not in ['edad_sexo','sin_profundidad']:
  cc+=['dep'+str(i) for i in how]
 if model=='PMD':cc+=['PMD']
 if model=='beta':cc+=['beta']
 if model=='captura':cc+=['mito','complejidad','celulas']
 if model=='diagnostico':cc+=['enfermo']
 return [a for a in cc if t[a].nunique()>1]
def design(d,how,key='dx',model='principal'):
 u=d.copy()
 name={'dx':'enfermo','tau':'pTau','amyloid':'beta','phf':'PHF','densidad':'densidad','Braak':'br'}[key]
 if model in ['PMD','beta']:u=u.dropna(subset=[model])
 if model=='dentro_AD':u=u[u.dx=='AD']
 if model.startswith('omite_'):u=u[u.lote!=int(model[-1])]
 u=u.dropna(subset=[name])
 u['x']=u[name] if key=='dx' else u[name].rank(pct=True)
 cc=adjust(u,how,model)
 assert not u[cc+['x']].isna().any().any()
 if len(u)<len(cc)+5 or u.x.nunique()<2:return None,None
 return u,cc
def fit(d,how,y,key='dx',model='principal'):
 t,cc=design(d,how,key,model)
 if t is None:return
 t['y']=y.loc[t.index]
 if t.y.std()<1e-10:return
 try:o=regress(t,'x','y',cc)
 except AssertionError:return
 return dict(**o,ad=int(t.enfermo.sum()),gl=len(t)-len(cc)-2)
def fltest(d,how,y,key,B=99999):
 u,cc=design(d,how,key)
 C=matrix(u,cc);H=np.eye(len(u))-C@np.linalg.pinv(C);x=H@u.x.to_numpy();r=H@y.loc[u.index].to_numpy()
 x/=np.linalg.norm(x)
 r0=x@r/np.linalg.norm(r)
 # Permutar el residuo de respuesta dentro de lote y proyectar otra vez sobre las covariables.
 rng=np.random.default_rng(814964);null=[]
 for i in range(0,B,4000):
  n=min(4000,B-i);zz=np.zeros((n,len(u)))
  for ix in u.groupby('lote').indices.values():
   zz[:,ix]=r[ix][rng.random((n,len(ix))).argsort(axis=1)]
  z=zz@H
  null.extend((z@x/np.linalg.norm(z,axis=1)).tolist())
 return dict(B=B,p_permuta=(1+np.sum(abs(np.asarray(null))>=abs(r0)-1.e-10))/(B+1),r_permuta=r0)
def primary():
 q,x=load('297004')
 rows=[];names=[];t=terms();how=[0,1,9]
 for mode in ['autor','alternativa','modelo','segura','autor_qc','alternativa_qc','autor_comun','consenso','sin_cruce','suelta']:
  for cut in [10,5,20]:
   d,z,low=rowset(q,x,how,'MTG',mode,cut)
   if len(d)<12:continue
   out,s,y=signals(z,low)
   assert len(s)>=92
   for name,(u,L) in out.items():
    if name!='todos' and (cut!=10 or mode not in ['autor','alternativa','modelo']):continue
    for key in ['dx','tau','amyloid','phf','densidad','Braak']:
     if key not in ['dx','tau'] and (name!='todos' or cut!=10):continue
     adj=['principal']
     core=mode=='autor'and cut==10 and name=='todos'and key in ['dx','tau']
     if core:adj+=['sin','edad_sexo','sin_profundidad','captura','PMD','beta','omite_0','omite_1','omite_2']+(['dentro_AD','diagnostico']if key=='tau'else[])
     for model in adj:
      r=fit(d,how,u,key,model)
      if r is None:continue
      primary=core and model=='principal'
      if primary:
       r.update(fltest(d,how,u,key))
       assert np.isclose(r['r'],r['r_permuta'])
      rows.append(dict(modo=mode,umbral=cut,firma=name,terminos=L,variable=key,ajuste=model,primaria=primary,**r))
   if mode=='autor' and cut==10:
    for a in t.itertuples():names.append(dict(clase=a.clase,gen=a.gen,disponible=int(a.gen in x),direccion=np.sign(a.z),clasificador=a.clasificadores,mediana=s.minima.get(a.Index,np.nan)))
 result=pd.DataFrame(rows)
 assert result.primaria.sum()==2
 result.loc[result.primaria,'holm2']=holm(result.loc[result.primaria,'p'])
 result.loc[result.primaria,'holm2_permuta']=holm(result.loc[result.primaria,'p_permuta'])
 result['q_sensibilidad']=bh(result.p)
 save(result,'r6_nuevas_mtg')
 save(names,'r6_nuevas_mtg_cobertura')
 print(report(result[(result.modo.isin(['autor','alternativa','modelo']))&(result.umbral==10)&result.firma.eq('todos')&result.ajuste.eq('principal')&result.variable.isin(['dx','tau'])],'modo variable terminos n ad b li ls r p p_permuta holm2 omite_min omite_max',6),flush=True)
if __name__=='__main__':primary()
