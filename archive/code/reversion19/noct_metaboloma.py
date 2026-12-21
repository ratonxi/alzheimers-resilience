from noct_medidas import *
from scipy.spatial.distance import cdist
from scipy.stats import false_discovery_control as bh
C=['WT','WT_reto','shNoct','shNoct_reto']
WEIG={'basal':[-1,0,1,0],'estres':[0,-1,0,1],'interaccion':[1,-1,-1,1],
 'estres_WT':[-1,1,0,0],'estres_shNoct':[0,0,-1,1]}
RAT={'GSH/GSSG':('Glutathione','Glutathione disulfide'),
 'NADH/NAD+':('NADH','NAD+'),'NADP+/NAD+':('NADP+','NAD+'),
 'ATP/ADP':('Adenosine triphosphate (ATP)','Adenosine diphosphate (ADP)'),
 'PCr/Cr':('Phosphocreatine','CREATINE'),
 'GSH/precursor':('Glutathione','Gamma-L-Glutamylcysteine'),
 'GSH/oftalmato':('Glutathione','Ophthalmate'),
 'SAM/SAH':('S-Adenosylmethionine','S-Adenosylhomocysteine'),
 'colina/fosfocolina':('Choline','Phosphorylcholine')}
def raw_data():
 w=readbook(2)
 a=w.get_sheet_by_index(0).to_python()
 u=w.get_sheet_by_index(2).to_python()
 f=pd.DataFrame(a[9:],columns=range(42))
 m=pd.DataFrame(u[2:]).set_index(0)
 v=f.loc[:,17:28].to_numpy(float)
 raw=f.loc[:,5:16].to_numpy(float)
 assert (raw>0).all() and (v>0).all() and m.index.is_unique and 'NADPH' not in m.index
 for j,st in enumerate(['NoctKD_H2O2','NoctKD_FS','WT_H2O2','WT_FS']):
  assert all(st in a[8][q+3*j+i] for q in (5,17) for i in range(3))
 delta=cdist(np.log(v),np.log(m.to_numpy(float)))
 ii=delta.argmin(1)
 assert delta.min(1).max()<1e-10 and len(set(ii))==len(m)==len(f)==170 and (delta<1.e-10).sum()==170
 names=m.index[ii].tolist()
 assert ((v/raw).std(0)<1.e-12).all()
 def shape(t):return t.reshape(170,4,3)[:,::-1]
 x,y=shape(v),shape(raw)
 mm=x.mean(2)
 sd=x.std(2,ddof=1)
 fc=mm[:,2:]/mm[:,:2]
 p=stats.ttest_ind(x[:,:2],x[:,2:],axis=2,equal_var=False).pvalue
 for j,B in [(29,mm),(33,sd),(37,fc),(39,p)]:
  assert np.allclose(B,f.loc[:,j:j+B.shape[1]-1].to_numpy(float),atol=1.e-14,rtol=1.e-10)
 out=pd.DataFrame({'nombre':names,'nombre_1':f[0],'formula':f[1],'mz':f[3],'rt':f[4]})
 for j,nm in enumerate(C):
  out['media_'+nm]=mm[:,j];out['ee_'+nm]=sd[:,j]/np.sqrt(3)
 for j,nm in enumerate(['basal','estres']):
  out['factor_'+nm]=fc[:,j];out['p_'+nm]=p[:,j];out['q_'+nm]=bh(p[:,j])
 tsv(out,'metabolitos')
 z=tsv([dict(grupo=C[j],columna=k+1,escalado=(x/y)[0,j,k],area=y[:,j,k].sum(),
             normalizada=x[:,j,k].sum(),geom=np.exp(np.log(y[:,j,k]).mean())) for j in range(4) for k in range(3)],'escalas')
 print('170 perfiles, 340 p',np.max(np.abs(f.loc[:,39:40].to_numpy(float)-p)), 'suma norm max/min',z.normalizada.max()/z.normalizada.min())
 return names,x,y
def figure3(names,x):
 a=readbook(1).get_sheet_by_index(2).to_python()
 rep={'L-Methionine':'L-(-)-Methionine','Glutatmine':'Glutamine','S-Lactoylgluathione':'S-Lactoylglutathione'}
 checks=[]
 for pos,end,g in [(2,9,0),(11,22,1),(24,31,0),(33,40,1)]:
  for i in range(pos,end,2):
   name=rep.get(a[i][2].strip(),a[i][2].strip());k=names.index(name)
   for ref,j in [(i,g),(i+1,g+2)]:
    w=x[k,j]
    f=np.array([float('%.3g'%q) for q in w]);m,e=a[ref][4:6]
    checks.append(dict(nombre=name,grupo=C[j],media=m,EE=e,error=w.mean()-m,error_EE=stats.sem(w)-e,
      dif_3c=f.mean()-m,dif_3c_EE=stats.sem(f)-e,rel=100*(w.mean()/m-1),rel_EE=100*(stats.sem(w)/e-1)))
 t=tsv(checks,'fig3_compara')
 print('3 cifras',((abs(t.dif_3c)<=.51)&(abs(t.dif_3c_EE)<=.51)).sum(),'sobre',len(t))
def perf(t,names):
 o=[]
 mu=t.mean(-1);s=t.var(-1,ddof=1)/3
 for wname,v in WEIG.items():
  c=np.array(v)
  b=mu@c;se=np.sqrt(s@(c*c));df=se**4/((s*s)@(c**4)/2)
  p=2*stats.t.sf(abs(b/se),df)
  hw=stats.t.ppf(.975,df)*se
  # The 4 groups are saturated. HC3 = conventional SE times sqrt(3/2), also for a contrast.
  ps=2*stats.t.sf(abs(b/(se*np.sqrt(1.5))),df)
  loo=(b[:,None,None]-c[None,:,None]*(t-mu[:,:,None])/2).reshape(len(t),12)
  diff=np.vstack([b,loo.T])
  M=pd.DataFrame(dict(nombre=names,contraste=wname,log2=b,factor=2**b,EE=se,gl=df,li=2**(b-hw),
     ls=2**(b+hw),p=p,q=bh(p),p_HC3=ps,q_HC3=bh(ps),min_omite=2**diff.min(0),max_omite=2**diff.max(0)))
  if np.count_nonzero(c)==2:
   v=t[:,c!=0].reshape(len(t),6)
   P=np.array([[1/3 if i in s else -1/3 for i in range(6)] for s in itertools.combinations(range(6),3)]).T
   M['p_exacto']=np.mean(abs(v@P)>=abs(b[:,None])-1.e-10,axis=1)
  o.append(M)
 g=pd.concat(o,ignore_index=True)
 g['q_conjunta']=bh(g.p)
 return g
def run():
 names,x,y=raw_data()
 figure3(names,x)
 observed=np.log2(x);z=np.log2(y)
 common=z-z.mean(0)
 center=z-np.median(z-np.mean(z,axis=(1,2),keepdims=True),axis=0)
 forms={'normal':observed,'cruda':z,'CLR':common,'mediana':center}
 u=pd.concat([perf(a,names).assign(escala=k) for k,a in forms.items()],ignore_index=True)
 u=tsv(u,'met_log')
 q=u[u.escala=='normal']
 print(q.assign(bh=q.q<.05,joint=q.q_conjunta<.05,hc=q.q_HC3<.05).groupby('contraste')[['bh','joint','hc']].sum())
 for i,j in RAT.values():
  assert all(np.allclose(t[names.index(i)]-t[names.index(j)],z[names.index(i)]-z[names.index(j)]) for t in forms.values())
 rr=np.stack([z[names.index(i)]-z[names.index(j)] for i,j in RAT.values()])
 out=perf(rr,list(RAT))
 tsv(out,'met_razones')
 print(out.loc[out.nombre.eq('GSH/GSSG'),['nombre','contraste','factor','li','ls','p','q','p_HC3']].round(5).to_string(index=False))
 cols=u.pivot(index=['nombre','contraste'],columns='escala',values='factor')
 cols=cols.assign(minimo=u.groupby(['nombre','contraste']).min_omite.min(),maximo=u.groupby(['nombre','contraste']).max_omite.max())
 cols['sostiene']=(cols.minimo>1)|(cols.maximo<1)
 tsv(cols.reset_index(),'met_omite')
if __name__=='__main__':
 assert __debug__
 run()
