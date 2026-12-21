from gvd_paneles import *
from gvd_cotas import one
def profiles4():
 z,g,idx=getsource();w=refs()
 cols={'part':z.mean(axis=0)}
 a,b,c,d=idx
 top=g.loc[np.r_[a,b,c,d]]
 cols['gvd']=((top.loc[a].mean()-top.loc[b].mean())+(top.loc[c].mean()-top.loc[d].mean()))/2
 m,e=read_raw()
 for kind in ['AT8','GVD']:
  parts=[]
  for lt in ['A','B']:
   i=m.index[m.type.eq(kind)&m.cohort.eq(lt)];j=m.index[m.type.eq('control')&m.cohort.eq(lt)]
   t=g.loc[np.r_[i,j]].dropna(axis=1)
   parts.append(t.loc[i].mean()-t.loc[j].mean())
  cols[kind+'_control']=(parts[0]+parts[1])/2
 for tag,w0 in w.items():cols[tag]=w0
 return pd.DataFrame(cols),z,g,idx
PRIMARY=['part','gvd','congelado_Original','fijado_Original']
def assayer(genes):
 z=gr().reindex(genes)
 q=upan().reindex(genes)
 d=z[['SP','Rata','Soma','Humano','ab_2017','ab_2025']].copy()
 for name in ['long_cds','long_gene']:d[name]=np.log(z[name].where(z[name]>0))
 for name in ['ln_aa','rbp_plus','rib','mem','nuc','syn_plus','chap','traduccion','csk','tm','mit','hpa','hpa_nuc','hpa_mem','hpa_mit','hpa_cyt','pm','glyco','secret','adh','ves']:d[name]=q[name].astype(float)
 return d
def prediction(Y,D,loo=True):
 Y=np.asarray(Y,float)
 if D.shape[1]==0:return Y if not loo else Y-Y.mean(axis=0)
 keep=[k for k in D if D[k].nunique()>2 or D[k].value_counts().min()>=5]
 if not keep:return Y-Y.mean(axis=0)
 X=D[keep].to_numpy(dtype=float)
 X=X[:,X.std(axis=0)>1.e-10]
 Z=np.c_[np.ones(len(X)),st(X)]
 inv=np.linalg.pinv(Z)
 h=(Z*inv.T).sum(axis=1)
 if h.max()>.995:raise ValueError((h.max(),len(h),keep))
 raw=Y-Z@(inv@Y)
 if loo:return raw/(1-h[:,None])
 return raw
def corrform(t,cols):
 M=t[cols].values
 C=np.corrcoef(M.T)
 return {a+'__'+b:C[i,j] for i,a in enumerate(cols) for j,b in enumerate(cols) if j>i}
def contrast_groups(t,p,cols,model):
 res=[]
 for key in p.columns:
  if p[key].nunique()!=2:continue
  mask=p[key].eq(True).values
  if mask.sum()<5 or (~mask).sum()<5:continue
  dd=t[cols]
  vals=dd[mask].mean()-dd[~mask].mean()
  vv=vals/dd.std()
  out=dict(modelo=model,grupo=key,genes=len(p),dentro=mask.sum(),mismo=(vv>1.e-7).all() or (vv<-1.e-7).all(),minabs=abs(vv).min())
  for k in cols:out[k]=vals[k];out[k+'_z']=vv[k]
  res.append(out)
 return res
def robust(z,g,idx,p0):
 rows=[];grups=[];sets0=[]
 panel4=p0[PRIMARY].dropna();ann=assayer(panel4.index)
 op=['SP','Rata','Soma']
 sets={'todo':[],'sp':['SP'],'sp_rata':['SP','Rata'],'tres':op,'cuatro':op+['Humano'],'anotacion':['ln_aa','rbp_plus','rib','mem','nuc','syn_plus','chap','traduccion','csk','tm','mit','pm','glyco','secret','adh','ves'],'celulas':['hpa','hpa_nuc','hpa_mem','hpa_mit','hpa_cyt'],'tamano':['ln_aa','long_cds','long_gene','ab_2017','ab_2025']}
 sets['completo']=op+sets['anotacion']+sets['celulas']+sets['tamano'][1:]
 for name,cc in sets.items():
  A=ann[cc].dropna()
  if len(cc)==0:A=ann.iloc[:,:0]
  q=panel4.reindex(A.index)
  qf=upan().reindex(A.index)
  rawdata=q.values
  r=prediction(rawdata,A,False)
  rloo=prediction(rawdata,A,True) if cc else rawdata
  adj=pd.DataFrame(r,index=A.index,columns=PRIMARY)
  adjloo=pd.DataFrame(rloo,index=A.index,columns=PRIMARY)
  for tag,t in [('antes',q),('despues',adj)]:
   samep=(t>0).all(axis=1);samen=(t<0).all(axis=1)
   rows.append(dict(panel=name,modelo=tag,genes=len(t),positivos=samep.sum(),negativos=samen.sum(),**corrform(t,PRIMARY)))
  if name in ['todo','tres','completo']:
   grups+=contrast_groups(adj,qf,PRIMARY,name)
   normal=adjloo/adjloo.std(axis=0)
   work=adjloo.copy()
   work['signo']=np.where((adjloo>0).all(axis=1),1,np.where((adjloo<0).all(axis=1),-1,0))
   work['menor']=normal.abs().min(axis=1)*work.signo
   work['min_abs']=abs(work.menor)
   # Independent measurements are available in PART and GVD only.
   U=prediction(z[A.index].values.T,A,True).T if cc else z[A.index].to_numpy()
   gm=g.loc[np.concatenate(idx),A.index]
   V=prediction(gm.values.T,A,True).T if cc else gm.values
   chunk=np.split(V.T,np.cumsum(list(map(len,idx)))[:-1],axis=1)
   est=mass(*chunk)
   work['gvd_pmax']=est['p_max'];work['gvd_min']=est['b_min'];work['gvd_max']=est['b_max']
   work['part_positivos']=(U>0).sum(axis=0)
   work['part_p']=(abs(signs(len(U))@U)>=abs(U.sum(axis=0))-1.e-10).mean(axis=0)
   work['modelo']=name
   work['coincide_dos']=(work.gvd_min*work.part>0)&(work.gvd_max*work.part>0)
   work['p_interseccion']=np.where(work.coincide_dos,work[['part_p','gvd_pmax']].max(axis=1),1.)
   work['q_interseccion']=bh(work.p_interseccion)
   for c in ['AT8_control','GVD_control','congelado_Combined','fijado_Combined']:work[c]=p0[c].reindex(A.index)
   sets0.append(work.rename_axis('gen').reset_index().sort_values('min_abs',ascending=False))
 return pd.DataFrame(rows),pd.DataFrame(grups),pd.concat(sets0,ignore_index=True)
def go():
 p,z,g,idx=profiles4()
 a,b,c=robust(z,g,idx,p)
 save(a,'hipo_cruce_4');save(b,'hipo_grupos_4');save(c,'hipo_moleculas_4')
 print(report(a[a.panel.isin(['todo','sp','tres','cuatro','anotacion','completo'])],'panel modelo genes positivos negativos part__gvd part__congelado_Original part__fijado_Original gvd__congelado_Original gvd__fijado_Original'))
 for model in ['todo','tres','completo']:
  u=b[b.modelo.eq(model)&b.mismo].nlargest(4,'minabs')
  v=c[c.modelo.eq(model)].nlargest(6,'min_abs')
  print(model,len(c[c.modelo.eq(model)]),int((c[c.modelo.eq(model)].q_interseccion<.05).sum()))
  print(report(u,'grupo dentro '+' '.join(PRIMARY)))
  print(report(v,'gen '+' '.join(PRIMARY)+' min_abs gvd_pmax part_p',4))
if __name__=='__main__':go()
