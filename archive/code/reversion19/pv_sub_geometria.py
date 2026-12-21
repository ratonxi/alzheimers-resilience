"""Proyección de contrastes independientes en subículo de ratón. Plan PV_SUBICULO.md."""
from pv_sub_lectura import *
from scipy.stats import rankdata
BASEV='SYP SYN1 SYT1 SNAP25 STXBP1'.split()
PRE='SYP RAB3A SYT1 STXBP1 SNAP25'.split()
GR=['VGF','SCG2','SCG3']
CONTRASTES={'G':(GR,BASEV),'S':(GR[1:],BASEV),'V':(['VGF'],GR[1:]),'VGF_ref':(['VGF'],BASEV),'RPH3A_pre':(['RPH3A'],PRE),'CAP2_DDIT3':(['CAP2'],['DDIT3']),'FBXW7_DDIT3':(['FBXW7'],['DDIT3']),'RSRP1_LONP1':(['RSRP1'],['LONP1'])}
FAMILIAS={'GABA_sintesis_envase':'GAD1 GAD2 SLC32A1'.split(),'procesamiento':'CPE PCSK1 PCSK2 SCG5 PTPRN2'.split(),'presinapsis':BASEV,'GABA_destino':'GABRA1 GABRB2 GABRG2 GPHN'.split(),'glutamato_destino':'GRIA1 GRIA2 GRIN1 DLG4'.split()}
EXTRAS='APP APOE MAPT DDN SGK1 NEFL GRIN2B NRXN3 NRXN2 NRXN1 DLG3 PVALB SST RPH3A NPTXR NPTX2 NRN1 CALB1 CCK SLC17A7 NPY GAD1 GAD2 PTPRN PTPRN2 HSPA9 HSPA5 HSPD1 GAP43 CHGA CHGB BDNF GABRA5 SYN2 GABBR1 GABBR2 KIFC2 FLRT1 TRMT11 COPS8'.split()
ORDER=np.array(list(itertools.combinations(range(6),3)))
M=np.array([[1. if k not in j else -1. for k in range(6)]for j in ORDER])/3
assert M.shape==(20,6) and np.allclose(M[0],-M[-1])
DIFF=np.stack([np.eye(6)[j]-np.eye(6)[i]for i in range(3)for j in range(3,6)])
def omit():
 a=[]
 for drop in range(6):
  col=np.arange(6)
  x=(col<3)&(col!=drop);y=(col>=3)&(col!=drop)
  a.append(y/y.sum()-x/x.sum())
 return np.stack(a)
OMIT=omit()
def holm(p):
 p=np.nan_to_num(np.asarray(p),nan=1.);j=np.argsort(p)
 a=np.empty_like(p);a[j]=np.minimum(1,np.maximum.accumulate(p[j]*(len(p)-np.arange(len(p)))))
 return a
def fdr(p):
 p=np.nan_to_num(np.asarray(p),nan=1.);j=np.argsort(p)
 a=np.empty_like(p);a[j]=np.minimum(1,np.minimum.accumulate((p[j]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
 return a
def center(x,how,idx):
 if how=='tabla':return x.copy()
 if how=='media':return x-x.mean(axis=-1,keepdims=True)
 if how=='mediana':return x-np.median(x,axis=-1,keepdims=True)
 if how=='rango':return (rankdata(x,axis=-1)-.5)/x.shape[-1]-.5
 if how=='sinapsis':
  j=idx.get_indexer(BASEV);assert (j>=0).all()
  return x-x[:,:,j].mean(axis=-1,keepdims=True)
 raise KeyError(how)
def scale(x):
 s=x-x.mean(axis=-1,keepdims=True)
 return s/np.maximum(np.linalg.norm(s,axis=-1,keepdims=True),1.e-16)
def background(x):
 c0=x[ORDER];c1=x[5-ORDER]
 return (c0.var(1,ddof=1)+c1.var(1,ddof=1)).mean(1)/3.
def metrics(x,y):
 # Ninguna proteína se permuta independientemente de las demás.
 a=M@x;b=M@y;n=a.shape[1];r=scale(a)@scale(b).T
 xy=(a@b.T)/n;aa=(a*a).mean(1);bb=(b*b).mean(1)
 delta=bb[None,:]+2*xy;end=aa[:,None]+delta
 assert np.isclose(end[0,0],((a[0]+b[0])**2).mean())
 va,vb=aa-background(x),bb-background(y)
 cross=vb[None,:]+2*xy
 def denom(v,d):return v/d if d>0 else np.nan
 def ext(c,k):
  return {k+'_p_fija':np.mean(c[0]<=c[0,0]+1e-12),k+'_p_enfermedad':np.mean(c[:,0]<=c[0,0]+1e-12),k+'_p_doble':np.mean(c<=c[0,0]+1e-12),k+'_p_fija_bilateral':np.mean(abs(c[0])>=abs(c[0,0])-1.e-12)}
 iu=(np.sign(a[0])*np.sign(b[0])<0)
 vals=dict(genes=n,r=r[0,0],rho=stats.spearmanr(a[0],b[0]).statistic,cruz=xy[0,0],lesion=aa[0],accion=bb[0],suma=end[0,0],diferencia=delta[0,0],proyeccion=-xy[0,0]/aa[0],lesion_aj=va[0],accion_aj=vb[0],suma_aj=va[0]+cross[0,0],diferencia_aj=cross[0,0],proyeccion_aj=denom(-xy[0,0],va[0]),contrarios=iu.sum(),frac=iu.mean(),**ext(r,'cor'),**ext(xy,'cruz'),**ext(delta,'cambio'),**ext(cross,'delta_aj'))
 for k,design in [('par',DIFF),('omite',OMIT)]:
  av=design@x;bv=design@y
  for s,t in [('A',scale(av)@scale(b[:1]).T),('B',scale(a[:1])@scale(bv).T),('AB',scale(av)@scale(bv).T)]:
   keys=k+'_'+s+'_'
   vals.update({keys+'n':t.size,keys+'op':int((t<0).sum()),keys+'min':t.min(),keys+'max':t.max()})
 return vals
def classify(x):
 # x de forma (6,n). Contraste de medias en escala lineal y t en escala log.
 u=x[ORDER];v=x[5-ORDER]
 with np.errstate(divide='ignore',invalid='ignore'):
  m=v.mean(1)-u.mean(1);s=np.sqrt((u.var(1,ddof=1)+v.var(1,ddof=1))/3)
  p=2*stats.t.sf(abs(m/s),4)
  ratios=np.mean(2**v,axis=1)/np.mean(2**u,axis=1)
 return np.where(p<.05,np.where(ratios>1.2,1,np.where(ratios<1/1.2,-1,0)),0).astype(np.int32)
def counts(x,y):
 a=classify(x);b=classify(y)
 sg=a@b.T;all0=abs(a)@abs(b).T;op=(all0-sg)//2;eq=(all0+sg)//2
 assert (op[0,0]==(a[0]*b[0]<0).sum())and(eq[0,0]==(a[0]*b[0]>0).sum())
 return dict(elegidos_A=int(np.count_nonzero(a[0])),elegidos_B=int(np.count_nonzero(b[0])),opuestos=op[0,0],mismo=eq[0,0],p_op_fija=np.mean(op[0]>=op[0,0]),p_op_enfermedad=np.mean(op[:,0]>=op[0,0]),p_op_doble=np.mean(op>=op[0,0]),p_dif_fija=np.mean(sg[0]<=sg[0,0]),p_dif_doble=np.mean(sg<=sg[0,0]))
def tests(db,raw):
 out=[];sub=[];numbers=[]
 for key in ['unico','mediana','acceso','iBAQ']:
  idx,z=clean(db,'unico' if key=='iBAQ'else key,raw if key=='iBAQ'else None)
  for tag in ['mediana','tabla','media','rango','sinapsis']:
   if tag=='sinapsis'and key=='acceso':continue
   zz=center(z,tag,idx)
   for mode in ['todos','sin_APP_APOE']:
    if key=='acceso'and mode!='todos':continue
    ix=~idx.isin(['APP','APOE']) if mode=='sin_APP_APOE' else np.ones(len(idx),bool)
    y=zz[:,:,ix]
    for j,k in enumerate(AGES):
     call=dict(etapa=k,id=key,centro=tag,muestra=mode)
     out.append(dict(**call,**metrics(y[j],y[3])))
     if tag in ['tabla','mediana']and key=='unico'and mode=='todos':
      numbers.append(dict(**call,**counts(y[j],y[3])))
      a=M@y[j];b=M@y[3]
      for i,l in enumerate(idx):
       sub.append(dict(**call,gen=l,lesion=a[0,i],accion=b[0,i],producto=a[0,i]*b[0,i],residuo=a[0,i]+b[0,i]))
 q=pd.DataFrame(out);flag=(q.id=='unico')&(q.centro=='mediana')&(q.muestra=='todos')
 for c in ['cor_p_fija','cruz_p_fija','cor_p_doble']:
  q.loc[flag,c+'_holm3']=holm(q.loc[flag,c])
 return q,pd.DataFrame(numbers),pd.DataFrame(sub)
def panels(idx,z):
 plans=[];data={}
 def group(g):return [gene for gene in g if gene in idx]
 def avg(g):return z[:,:,idx.get_indexer(g)].mean(axis=2)
 for tag,(a,b)in CONTRASTES.items():
  g=group(a+b);ok=len(g)==len(a+b)
  plans.append(dict(medida=tag,objetivo=len(a+b),medidos=len(g),presentes=','.join(g),faltan=','.join(sorted(set(a+b)-set(g))),procede=ok))
  if ok:data[tag]=avg(a)-avg(b)
 for tag,a in FAMILIAS.items():
  g=group(a);ok=len(g)>=2
  plans.append(dict(medida=tag,objetivo=len(a),medidos=len(g),presentes=','.join(g),faltan=','.join(sorted(set(a)-set(g))),procede=ok))
  if ok:data[tag]=avg(g)
 genes=set(EXTRAS+sum(FAMILIAS.values(),[])+sum([a+b for a,b in CONTRASTES.values()],[]))
 for gene in sorted(genes):
  if gene in idx:data[gene]=avg([gene])
 assert np.allclose(data['G'],data['S']+data['V']/3)
 return data,pd.DataFrame(plans)
def info(a,b):
 x=M@a;y=M@b
 # Las matrices de asignaciones incluyen la real y su complementaria.
 def tail(z):return np.mean(abs(z)>=abs(z[0])-1e-11)
 prod=x[:,None]*y[None,:]
 i,j=x[0],y[0]
 t=abs(i+j)-abs(i)
 return dict(lesion=i,pct_lesion=100*np.expm1(i*np.log(2)),p_lesion=tail(x),accion=j,pct_accion=100*np.expm1(j*np.log(2)),p_accion=tail(y),p_contraria_fija=np.mean(prod[0]<=prod[0,0]+1e-12),p_contraria_doble=np.mean(prod<=prod[0,0]+1e-12),residuo=i+j,cambio_abs=t,pares_lesion=np.sum(np.sign(i)*DIFF@a>1.e-12),pares_accion=np.sum(np.sign(j)*DIFF@b>1.e-12))
def supervised(db):
 idx,X=clean(db)
 tags=[];prev=None;allstats=[]
 for method in ['mediana','tabla','media']:
  z=center(X,method,idx)
  d,plan=panels(idx,z)
  vals=np.stack([d[k]for k in CONTRASTES if k in d])
  if prev is None:prev=vals
  else:assert np.allclose(prev,vals)
  for j,m in enumerate(AGES):
   for name,t in d.items():
    label='plan'if name in CONTRASTES or name in FAMILIAS else 'gen'
    tags.append(dict(medida=name,clase=label,etapa=m,centro=method,**info(t[j],t[3])))
  for l,k in enumerate(CONDITIONS):
   z0=effects(z[l].T);pv=z0[2];q=fdr(pv)
   allstats.append(pd.DataFrame(dict(centro=method,estudio=k,gen=idx,log2=z0[0],razon=z0[1],p_t=pv,q_t=q)))
 q=pd.DataFrame(tags)
 for field,cols in [('p_lesion',['clase','centro','etapa']),('p_contraria_doble',['clase','centro','etapa']),('p_accion',['clase','centro','etapa'])]:
  q[field+'_holm']=q.groupby(cols)[field].transform(holm)
 return q,plan,pd.concat(allstats,ignore_index=True)
def exact_lists(db,orig):
 reports=[];chains=[]
 for i in AGES:
  u,a=db[i];v,b=db['PV']
  d=u.merge(v,on=['gen','ident'],how='inner',suffixes=('_A','_B'))
  pairs=d.pred_A*d.pred_B
  one=d[~d.duplicated(['gen','ident'],keep=False)]
  t=one.pred_A*one.pred_B
  o=orig.merge(one[t<0],on=['gen','ident'])
  reports.append(dict(etapa=i,brutas=len(d),unicas=len(one),a_favor=int((t<0).sum()),en_contra=int((t>0).sum()),en_lista=len(o),completas=int((one.completo_B&(t<0)).sum()),descartadas_por_duplicados=int((pairs!=0).sum()-(t!=0).sum())))
  chains.append(one.loc[t!=0,['gen','ident','pred_A','pred_B','ratio_A','ratio_B','completo_B']].assign(etapa=i))
 return pd.DataFrame(reports),pd.concat(chains,ignore_index=True)
def main():
 import argparse
 q=argparse.ArgumentParser()
 q.add_argument('--entradas',type=Path,default=Path('fuentes'))
 q.add_argument('--descargar',action='store_true')
 q.add_argument('--salida',type=Path,default=Path('recalculo'))
 args=q.parse_args()
 args.salida.mkdir(parents=True,exist_ok=True)
 db,u,diag,a=read(args.entradas,args.descargar)
 au=author(db,u);assert np.array_equal(au.cercanas.to_numpy(),[45,0,0,45])
 rec,ref=exact_lists(db,u)
 print(rec.to_string(index=False),flush=True)
 g,n,by=tests(db,a)
 print(g.query('id=="unico" and muestra=="todos" and centro=="mediana"')[['etapa','r','rho','cruz','lesion','accion','diferencia','lesion_aj','accion_aj','diferencia_aj','cor_p_fija','cor_p_doble','par_AB_op']].round(5).to_string(index=False),flush=True)
 print(n[['etapa','centro','opuestos','mismo','p_op_fija','p_op_doble']].to_string(index=False),flush=True)
 pan,cov,stats0=supervised(db)
 print(pan.query('etapa==6 and centro=="mediana" and clase=="plan"')[['medida','pct_lesion','pct_accion','p_lesion','p_accion','pares_accion']].round(4).to_string(index=False),flush=True)
 for name,frame in dict(control=diag,articulo=au,listas=rec,cruce=ref,perfiles=g,intersecciones=n,aportacion=by,paneles=pan,cobertura=cov,genes=stats0).items():
  frame.to_csv(args.salida/('pv_sub_'+name+'.tsv'),sep='\t',index=False,lineterminator='\n',float_format='%.12g')
if __name__=='__main__':main()
