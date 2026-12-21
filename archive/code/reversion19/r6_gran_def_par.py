from r6_gran_def_cv import *
from deep_lee import computed
from r6_somas import cmp
def calc2(W,y,lot):
 a,b=np.meshgrid(np.flatnonzero(y==1),np.flatnonzero(y==0));a=a.ravel();b=b.ravel()
 M=np.eye(len(W))-W@np.linalg.pinv(W)
 det=M[a,a]*M[b,b]-M[a,b]*M[b,a]
 ok=det>1.e-10
 a=a[ok];b=b[ok];det=det[ok]
 r=M@y
 # Residuo de validación tras quitar simultáneamente un caso y un control.
 ra=(r[a]*M[b,b]-r[b]*M[a,b])/det
 rb=(r[b]*M[a,a]-r[a]*M[b,a])/det
 delta=1.-ra+rb
 for j in np.linspace(0,len(a)-1,7).astype(int):
  t=np.ones(len(y),bool);t[[a[j],b[j]]]=False
  g=np.linalg.lstsq(W[t],y[t],rcond=None)[0]
  assert np.isclose(delta[j],(W[a[j]]-W[b[j]])@g,atol=1.e-7)
 return a,b,delta
def control():
 rows=[]
 for k in SITES:
  u,Z,x,y,H,cc=grams(k)
  lot=u.lote.values
  A=u[cc].values.astype(float)
  A=np.c_[np.ones(len(A)),(A-A.mean(0))/A.std(axis=0)]
  for label,T in ([('lote',Z),('sin_lote',A)]if k not in UW else [('sin_lote',A)]):
   res={};generic=None
   for name,z in classif(x):
    W=np.column_stack([T,z]);assert np.linalg.matrix_rank(W)==W.shape[1]
    a,b,p=calc2(W,y,lot)
    ind=a*len(y)+b
    generic=set(ind)if generic is None else generic.intersection(ind)
    res[name]=pd.Series(p,index=ind)
   take=sorted(generic);a=np.array(take)//len(y);b=np.array(take)%len(y)
   for sel,mask in [('todos',np.ones(len(a),bool)),('mismo_lote',lot[a]==lot[b])]:
    hit={}
    for name,p in res.items():
     h=p.loc[take].to_numpy()[mask]
     hit[name]=(h>1.e-9).astype(float)+.5*(abs(h)<=1.e-9)
    for name,xx in hit.items():
     dd=xx-hit['VGF'];dist=np.abs(dd)
     if not len(dd):continue
     personas=np.union1d(a[mask],b[mask])
     alt=np.array([dd[(a[mask]!=i)&(b[mask]!=i)].mean()for i in personas])
     rows.append(dict(area=k,ajuste=label,comparacion=sel,modelo=name,pares=len(xx),posibles=int(y.sum()*(len(y)-y.sum())),personas=len(personas),n=len(y),auc=xx.mean(),dif_vgf=dd.mean(),dif_base=xx.mean()-np.mean(hit['controles']),dif_una_min=alt.min(),dif_una_max=alt.max(),mas=(dd>0).sum(),menos=(dd<0).sum()))
 a=pd.DataFrame(rows)
 save(a,'r6_gran_trio_auc_pares')
 print(report(a[a.modelo.eq(CREL)],'area ajuste comparacion n pares auc dif_vgf dif_base dif_una_min',4),flush=True)
def overall():
 rows=[];cov=[]
 for j in [2,19]:
  d,x,u=computed(j)
  ac={'VGF':'O15240','SCG2':'P13521','SCG3':'Q8WXD2','SNAP25':'P60880','SYP':'P08247','SYN1':'P17600','SYT1':'P21579','STXBP1':'P61764','RPH3A':'Q9Y2J0','RAB3A':'P20336'}
  ix=u[u.gen.isin(GP)].copy()
  if j==2:ix=ix[(~ix.gen.duplicated(keep=False))|ix.uniprot.eq(ix.gen.map(ac))]
  ix=ix[~ix.gen.duplicated(keep=False)]
  t=x[ix.index].set_axis(ix.gen.to_numpy(),axis=1)
  assert t.columns.is_unique and set(G+V)<=set(t)
  v=contrasts(t)
  for col in ['gr','ves',CREL,BASE,'VGF_ves','quita_VGF','RPH3A_pre']:
   if col in v:cov.append(dict(tabla=j,senal=col,n=len(v),medidos=int(v[col].notna().sum())))
  for co,df in d.groupby('estudio'):
   for group,ref in [('AsymAD','AD'),('AsymAD','Control'),('AD','Control')]:
    for subset,gn in [('iguales',v.dropna(subset=[BASE])),('disponibles',v)]:
     a=df[df.dx.eq(group)];b=df[df.dx.eq(ref)]
     for g in v:
      y=gn[g].dropna()
      aa=y.loc[y.index.intersection(a.index)];bb=y.loc[y.index.intersection(b.index)]
      if min(len(aa),len(bb))<6:continue
      dif=aa.mean()-bb.mean()
      t0=stats.ttest_ind(aa,bb,equal_var=False)
      ci=t0.confidence_interval()
      rows.append(dict(tabla=j,estudio=co,grupo=group,ref=ref,conjunto=subset,senal=g,n1=len(aa),n0=len(bb),b=dif,li=ci.low,ls=ci.high,p=t0.pvalue,p_rango=stats.mannwhitneyu(aa,bb).pvalue))
 s=pd.DataFrame(rows);s['q']=bh(s.p)
 save(s,'r6_gran_trio_tejido');save(cov,'r6_gran_trio_tejido_cobertura')
 print(report(s[s.senal.isin([CREL,BASE,'VGF','RPH3A_pre'])&s.conjunto.eq('iguales')&s.tabla.eq(19)],'grupo ref senal n1 n0 b p p_rango q',5))
if __name__=='__main__':control();overall()
