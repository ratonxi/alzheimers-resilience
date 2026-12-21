from sea_test import *
TAGS=['ITG','STG','V1C']
def top6():
 z=tab('sea_clases_local');t=z[z.q_global<.05].copy()
 assert len(t)==6
 return [(x.clase,x.senal,x.resultado.removesuffix('_MTG'),x.r) for x in t.itertuples()]
def fixed(t,x,y,adj=('prof',),scale_y=True):
 # Equivalent to OLS with a fixed effect for every person and region.
 cols=['pid','region',x,y]+list(adj)
 u=t[cols].dropna()
 u=u[u.groupby('pid').pid.transform('size')>=2].copy()
 if len(u)<8 or u.pid.nunique()<8:return None
 w=pd.get_dummies(u.region,drop_first=True,dtype=float)
 if scale_y:u[y]=st(u[y])
 a=pd.concat([u[[x,y]+list(adj)],w],axis=1)
 f=a-a.groupby(u.pid).transform('mean');k=f.shape[1]-1
 mat=f.to_numpy(float)
 X=np.delete(mat,1,axis=1);Y=mat[:,1]
 if np.linalg.matrix_rank(X)<k:return None
 h=np.linalg.pinv(X);b=h@Y;res=Y-X@b
 z=np.eye(len(Y))-X[:,1:]@np.linalg.pinv(X[:,1:]);rx=z@X[:,0];ry=z@Y
 pc=rx@ry/(np.linalg.norm(rx)*np.linalg.norm(ry))
 assert np.isclose(rx@ry/(rx@rx),b[0])
 # re-fit by removing all rows of the omitted person with a block deletion identity.
 pp=np.unique(u.pid)
 lo=[]
 for pid in pp:
  j=u.pid.to_numpy()==pid
  block=np.eye(j.sum())-X[j]@h[:,j]
  if np.linalg.cond(block)>1.e10:return None
  lo.append(b[0]-h[0,j]@np.linalg.solve(block,res[j]))
 ix=u.pid.to_numpy()!=pp[-1]
 assert np.isclose(lo[-1],np.linalg.lstsq(X[ix],Y[ix],rcond=None)[0][0],atol=1.e-6)
 lo=np.asarray(lo);n=len(lo)
 se=np.std(lo,ddof=0)*np.sqrt(n-1)
 delta=se*stats.t.ppf(.975,n-1)
 return dict(n=n,campos=len(Y),b=b[0],r=pc,li=b[0]-delta,ls=b[0]+delta,se=se,p=stats.t.sf(abs(b[0]/se),n-1)*2,
       omite_min=lo.min(),omite_max=lo.max(),mismo_signo=np.sum(b[0]*lo>0))
def horizontal(d,stem,region,method,six):
 rows=[]
 for file,x,y,start in six:
  if stem!=file:continue
  name=y+'_'+region
  for setting,adj in [('original',['edad','mujer','pmi','rin','ph','prof']),('nucleos',['edad','mujer','pmi','rin','ph','prof','ln']),('corto',['prof'])]:
   s=d[[x,name]+adj].dropna()
   if len(s)<18 or s[x].std()<1.e-6:continue
   if s[adj].std().min()<1.e-6:continue
   r=regress(s,x,name,adj)
   rows.append(dict(clase=stem,senal=x,magnitud=y,ajuste=setting,region=region,metodo=method,ref=start,repite=start*r['r']>0,**r))
 return rows
def regional(stem):
 blocks=[]
 for rg in TAGS:
  d=data(stem,rg,HT)
  if d is None:continue
  v=d.copy()
  for k in ['NeuN','AT8','placas','nAT8']:v[k]=v[k+'_'+rg]
  v['pid']=v.index
  v['region']=rg;blocks.append(v)
 if len(blocks)<2:return None
 return pd.concat(blocks,ignore_index=True)
def main():
 t6=top6()
 rows=[];sec=[];qc=[]
 for stem in CLASSES:
  w=regional(stem)
  if w is None:continue
  for reg,method in [('MTG',V3),('DFC',V3),('MTG',MULTI),('DFC',MULTI),('ITG',HT),('STG',HT),('V1C',HT)]:
   d=data(stem,reg,method)
   if d is None:continue
   sec+=horizontal(d,stem,reg,method,t6)
   q,m=counts(stem,reg,method);x=m.loc[q.n>=50]
   for tag in ['MYO5B','MYO5A','NPTX2','NADK2','LRP1']:
    qc.append(dict(clase=stem,region=reg,metodo=method,gen=tag,n=len(x),ceros=(x[tag]==0).sum(),p10=x[tag].quantile(.1),mediana=x[tag].median(),p90=x[tag].quantile(.9),cpm=1.e6*x[tag].sum()/d.suma_X.sum()))
  pairs=[(x,y) for file,x,y,_ in t6 if file==stem]
  pairs+= [(x,y) for x in MAIN+['MYO5B','NPTX2','NADK2','LRP1','ampas','sinapsis'] for y in ['AT8','NeuN','placas']]
  for x,y in dict.fromkeys(pairs):
   r0=next((v for a,b,c,v in t6 if a==stem and x==b and y==c),None)
   for label,adj in [('prof',['prof']),('sin',[]),('nucleos',['prof','ln'])]:
    if r0 is None and label!='prof':continue
    fit=fixed(w,x,y,adj)
    if fit is None:continue
    rows.append(dict(clase=stem,senal=x,magnitud=y,ajuste=label,ref=r0,repite=(np.sign(fit['b'])==np.sign(r0)) if r0 is not None else None,**fit))
  print(stem,w.pid.nunique(),flush=True)
 a=pd.DataFrame(rows)
 a['q']=bh(a.p)
 save(a,'sea_regional')
 b=a[(a.ajuste=='prof')&a.ref.notna()].copy();assert len(b)==6
 b['holm']=holm(b.p)
 save(b,'sea_repeticion')
 s=pd.DataFrame(sec)
 s['q']=bh(s.p)
 save(s,'sea_por_region')
 save(qc,'sea_ceros')
 print(report(b,'clase senal magnitud n campos ref r p holm'))
 print(report(a[a.ajuste=='prof'].nsmallest(5,'p'),'clase senal magnitud n r p q'))
if __name__=='__main__':main()
