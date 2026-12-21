from auditar_ct import *
PRE='SYP SYN1 SYT1 SNAP25 STXBP1'.split()
GAD=['GAD1','GAD2']
GR=['VGF','SCG2','SCG3']
V1='ATP6V1A ATP6V1B2 ATP6V1C1 ATP6V1D ATP6V1E1 ATP6V1F ATP6V1G1 ATP6V1G2 ATP6V1H'.split()
V0='ATP6V0A1 ATP6V0C ATP6V0D1 ATP6V0E1'.split()
SEL='SST VGF SCG2 SCG3 NPTXR NPTX2 NRN1 GAD1 GAD2 SLC32A1 PVALB RPH3A SLC17A7 ATP6V1D ATP6V1A ATP6V0A1 DDIT3 RSRP1 LONP1 NRXN3 NRXN2 NRXN1 CAP2 FBXW7 SGK1 TMEM97 PGRMC1 BDNF'.split()
PIECES={'G_graninas':(GR,PRE),'S_sin_VGF':(GR[1:],PRE),'V_VGF_SCG':(['VGF'],GR[1:]),'sintesis_pre':(GAD,PRE),'GAD2_GAD1':([GAD[1]],[GAD[0]]),'VGAT_GAD':(['SLC32A1'],GAD),'bomba_V1_pre':(V1,PRE),'bomba_V0_pre':(V0,PRE),'V1D_V1':(['ATP6V1D'],[g for g in V1 if g!='ATP6V1D']),'V1_V0':(V1,V0),'NRXN3_rel':(['NRXN3'],['NRXN1','NRXN2']),'RSRP1_LONP1':(['RSRP1'],['LONP1']),'CAP2_DDIT3':(['CAP2'],['DDIT3']),'FBXW7_DDIT3':(['FBXW7'],['DDIT3']),'RPH3A_pre':(['RPH3A'],['SYP','RAB3A','SYT1','STXBP1','SNAP25'])}
def weights0(s,way):
 s=s.dropna().astype(float)
 if way=='principal':s=s.clip(*s.quantile([.01,.99]))
 elif way=='signo':s=np.sign(s)
 elif way=='rango':s=s.rank()
 elif way!='directo':raise KeyError(way)
 s=s-s.mean();s=s/s[s>0].sum()
 assert abs(s.sum())<1.e-10 and np.isfinite(s).all()
 return s
def fit_weights(allgenes,external,main):
 lib=allgenes.index
 out={};rec=[]
 def put(group,name,s,method,plus=(),minus=(),want1=None,want2=None):
  feed=dict(familia=group,panel=name,metodo=method,disponibles=len(s),numerador=len(plus),denominador=len(minus),total_numerador=want1,total_denominador=want2)
  if len(s)==0:
   rec.append(feed)
   return
  h=allgenes.loc[s.index]
  rec.append(dict(**feed,min_media_gen=h.mean(axis=1).min(),bajo1=h.mean(axis=1).lt(1).sum(),min_fpkm=h.min().min(),nulos=int(h.eq(0.).sum().sum())))
  out[(group,name,method)]=s
 for name in SEL:
  s=pd.Series([1.],index=[name])if name in lib else pd.Series(dtype=float)
  put('individual',name,s,'directo')
 for name,(a,b)in PIECES.items():
  g=[x for x in a if x in lib];h=[x for x in b if x in lib]
  s=pd.Series(dtype=float)
  if len(g)>=.7*len(a)and len(h)>=.7*len(b):
   s=pd.Series([1/len(g)]*len(g)+[-1/len(h)]*len(h),index=g+h)
  put('cociente',name,s,'directo',g,h,len(a),len(b))
 for m,mask in [('min1',main),('todas',np.ones(len(main),bool))]:
  for lab in external.columns:
   v=external[lab].reindex(lib[mask]).dropna()
   if lab=='nueve':
    v=weights0(v,'directo')
    put(m,lab,v,'directo')
   else:
    for mode in ['principal','signo','rango']:
     u=weights0(v,mode)
     put(m,lab,u,mode)
 return out,rec
def effectsCT(x):
 a,b,e=x[0];c,d,f=x[1]
 return {'extractos':a-b,'mas_Ab':c-a,'menos_Ab':d-b,'medio':f-e,'interaccion':c-d-a+b,'resta':c-d,'extracto_fondo':b-e}
def profiles(raw,ext,folder):
 X=cube(raw)
 ii=raw.gene_name.notna()&~raw.gene_name.duplicated(keep=False)
 z=X[:,:,:,ii];ix=pd.Index(raw.gene_name[ii].to_list())
 w=pd.DataFrame(z.reshape(-1,len(ix)).T,index=ix)
 out,rec=fit_weights(w,ext,w.mean(axis=1)>=1)
 ws=pd.concat(out,axis=1).reindex(ix).fillna(0.)
 save(rec,'perfil_cobertura',folder)
 signs=np.array(list(itertools.product([-1,1],repeat=3)))
 rows=[]
 for eps in [.5,.1,1.]:
  u=(np.log2(z+eps).reshape(-1,len(ix))@ws.values).reshape(2,3,3,-1)
  for lab,v in effectsCT(u).items():
   assert v.shape==(3,len(out))
   mu=v.mean(axis=0);sd=v.std(axis=0,ddof=1);ql=stats.t.ppf(.975,2)*sd/np.sqrt(3.)
   perm=(signs@v)/3;om=(3*mu[None,:]-v)/2
   p=np.mean(abs(perm)>=abs(mu)[None,:]-1.e-11,axis=0)
   for j,(k,g,m)in enumerate(out):
    rows.append(dict(eps=eps,familia=k,panel=g,metodo=m,contraste=lab,media=mu[j],lineas=3,positivo=int(sum(v[:,j]>0)),li=mu[j]-ql[j],ls=mu[j]+ql[j],minimo=min(v[:,j]),maximo=max(v[:,j]),omite_min=om[:,j].min(),omite_max=om[:,j].max(),p_exacta=p[j]))
 save(rows,'perfiles',folder)
 return pd.DataFrame(rows)
def nested(raw,folder):
 X=cube(raw)
 profiles=[]
 def corr0(a,b):
  a=a-a.mean();b=b-b.mean()
  return dict(prod=(a@b)/len(a),r=(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)))
 for eps in [.5,.1,1.]:
  f=np.log2(X+eps)
  for lab in ['principal','entrena','Rmedio','Rmedio_entrena','sin_filtro']:
   for metric in ['log2','centra_gen']:
    if metric=='centra_gen':
     # Al restar la media de cada gen entre las condiciones debe desaparecer el centro al formar contrastes.
     z=f-f.mean(axis=(0,1),keepdims=True)
    else:z=f
    A=z[0,0]-z[0,1]
    fits=effectsCT(z)
    for k in ['mas_Ab','menos_Ab','medio','interaccion','extractos']:
     b=fits[k]
     test=[]
     for i in range(3):
      sel=np.arange(3)!=i
      use=sel if 'entrena' in lab else np.ones(3,bool)
      if lab.startswith('Rmedio'):mask=X[0,2,use].mean(0)>1.
      elif lab=='sin_filtro':mask=np.ones(A.shape[1],bool)
      else:mask=X[:,:,use,:].mean((0,1,2))>=1
      a=A[sel,:].mean(0)
      test.append(dict(n=mask.sum(),**corr0(a[mask],b[i,mask])))
     t=pd.DataFrame(test)
     profiles.append(dict(eps=eps,metodo=lab,escala=metric,variable=k,nmin=t.n.min(),nmax=t.n.max(),r=t.r.mean(),r_min=t.r.min(),r_max=t.r.max(),producto=t['prod'].mean(),negativo=t.r.lt(0.).sum()))
 table=pd.DataFrame(profiles)
 a,b=[t.iloc[:,5:].to_numpy(dtype=float)for k,t in table.groupby('escala')]
 assert np.allclose(a,b)
 save(table,'dos_una',folder)
 return table


def report_individual(raw,folder):
 v=raw[raw.gene_name.isin(SEL)&~raw.gene_name.duplicated(keep=False)].copy()
 s=[]
 for t in raw:
  if not t.endswith('.padj'):continue
  name=t[:-5]
  for ix in v.index:
   s.append(dict(panel=v.at[ix,'gene_name'],contraste=name,l2fc=v.at[ix,name+'.l2fc'],padj=v.at[ix,t]))
 save(s,'marcadores',folder)
