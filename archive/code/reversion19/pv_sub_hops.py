from pv_sub_humanos import *
from pv_sub_juntas import pairs,signs
from gvd_paneles import upan
import paas_datos as pa
HOPS_SEL=['VPS39','VPS41']
CORE_H=['VPS11','VPS16','VPS18','VPS33A']
HOPS=CORE_H+HOPS_SEL
COR=['VPS8','TGFBRAP1']
HYD='CTSD CTSB CTSL CTSA CTSZ CTSC GAA HEXA HEXB GBA1 GLA MAN2B1 ACP2 PPT1 TPP1 GALC'.split()
diffs=[('HOPS_ext','CORVET_ext'),('HOPS','LAMP'),('HOPS','enzimas'),('LAMP','enzimas'),('HOPS','ATPasa1'),('HOPS','ATPasa0'),('HOPS','pre'),('HOPS','Rag'),('HOPS','Ragulator'),('HOPS','lisosoma'),('HOPS','endosoma'),('HOPS','graninas'),('LAMP','graninas'),('graninas','enzimas'),('ATPasa0','ATPasa1'),('ATPasa1','enzimas'),('ATPasa0','enzimas'),('lisosoma','enzimas'),('endosoma','enzimas'),('lisosoma','endosoma')]
def unip():
 df=upan();idx=df.index
 return dict(HOPS=HOPS,compartida=CORE_H,HOPS_ext=HOPS_SEL,CORVET_ext=COR,Rag=['RRAG'+g for g in 'ABCD'],Ragulator=['LAMTOR'+str(i)for i in range(1,6)],LAMP=['LAMP1','LAMP2'],enzimas=HYD,ATPasa1=list(idx[idx.str.startswith('ATP6V1')]),ATPasa0=list(idx[idx.str.startswith('ATP6V0')]),graninas=['VGF','SCG2','SCG3'],pre=BASEV,lisosoma=list(idx[df.lyso]),endosoma=list(idx[df.endo]),mito=list(idx[df.mit]))
def contains(tab,g):
 return list(tab.columns.intersection(g))
def scores(X):
 cov=[];z={};pan=unip()
 def add(k,p,q=None):
  avail=set(X.columns)
  one=set(p)&avail;two=(set(q)&avail)if q is not None else (avail-one)
  a=sorted(one-two);b=sorted(two-one)
  both=q is not None
  cov.append(dict(panel=k,n1=len(a),n2=len(b),lista1=' '.join(a),lista2=' '.join(b) if both else '',medible=min(len(a),len(b))>=2,entre=both))
  if min(len(a),len(b))<2:return
  z[k]=X[a].mean(axis=1)-X[b].mean(axis=1)
 for k,p in pan.items():add(k,p)
 for k,q in diffs:add(k+'_'+q,pan[k],pan[q])
 return pd.DataFrame(z),pd.DataFrame(cov)
def spacio(D,ser,mouse):
 X,cover=scores(D)
 z=[]
 if mouse:
  sg=signs(len(X))
  val=sg@X.to_numpy()
 for j,k in enumerate(X):
  p=perc(paired(X[k]))
  if mouse:p['p_perm']=np.mean(abs(val[:,j])>=abs(val[0,j])-1.e-10)
  z.append(dict(serie=ser,panel=k,**p))
 return pd.DataFrame(z),cover.assign(serie=ser),X
def spheroids():
 t=pa.table_paas(1)
 g=pa.protein_name([r[0]for r in t[1:]])
 raw=pd.DataFrame([r[1:]for r in t[1:]],index=g,columns=t[0][1:],dtype=float)
 ok=pa.direct()
 names=[c for c in raw if c.endswith('_PLD3') and c.endswith(('_Ctr_PLD3','_AD_PLD3'))]
 glia=pd.Series([int(c.endswith('_AD_PLD3'))for c in names])
 assert len(names)==14 and glia.sum()==6
 back=[p[:-4]+'noAb'for p in names]
 q=raw[names].T.reset_index(drop=True);b=raw[back].T.reset_index(drop=True)
 assert (q>=0).all().all()and np.isfinite(b).all().all() and len(q)==len(b)
 w=q.columns.intersection(ok.index)
 for p,subset in [('filtradas',w),('todas',q.columns[q.gt(0.).sum(axis=0)>=7])]:
  for off in [.1,1.]:
   x=np.log2(q[subset]+off);y=np.log2(b[subset]+off)
   if p=='filtradas'and off==.1:
    z=x[glia==1].mean()-x[glia==0].mean()
    assert np.allclose(z,ok.loc[subset,'directo_dif'])
   for tag,src in [('PLD3',x),('fondo',y),('delta',x-y)]:
    yield p+'_'+str(off)+'_'+tag,src,glia.to_numpy(),np.ones((len(glia),1))
def clinics():
 for k,var,u,Z,X,y,conf in studies():
  if var not in ('cel_sin','basico','local','pre_post','lesiones'):continue
  yield k,var,X,y,Z
def apply():
 h=homology();ds,o=lcm()
 d,group,ss=pairs(ds)
 q=d.dropna(axis=1);m=h.loc[h.index.intersection(q.columns)]
 X=q[m.index].copy().set_axis(m.values,axis=1)
 spatial=[];coverage=[];clinical=[];sph=[];by=[];each=[];decomp=[]
 for loc in ['P_D',2026,2025,2022]:
  if loc=='P_D':Z=X
  else:
   ppl,A,B=plprep(loc,'placas')
   Z=A-B
  a,z,w=spacio(Z,loc,loc=='P_D')
  if loc=='P_D':
   for k in sorted(set(group)):
    mask=group==k
    for key in w:
     vals=w.loc[mask,key]
     by.append(dict(grupo=k,panel=key,n=mask.sum(),b=vals.mean(),cambio=100*np.expm1(vals.mean()*np.log(2)),positivos=(vals>0.).sum()))
  spatial.append(a);coverage.append(z.assign(medida='zona'))
  genes=sorted(set(HOPS+COR+HYD+BASEV+['VGF','SCG3','SCG2','LAMP1','LAMP2','ATP9A','STX12','PLD3','CPE','SLC2A13','BORCS5','ARL8A','ATP8A1','ATG9A','CTSD']))
  for g in genes:
   if g not in Z:continue
   v=Z[g]-Z.drop(columns=g).mean(axis=1)
   each.append(dict(serie=loc,gen=g,**perc(paired(v))))
  if loc=='P_D':
   for label,sub in [('HOPS',HOPS),('COR',COR),('enzimas',HYD),('LAMP',['LAMP1','LAMP2'])]:
    v=q.loc[:,q.columns.intersection(sub)]
    for gene in v:decomp.append(dict(serie=loc,gen=gene,familia=label,n=len(v),b=v[gene].mean(),cambio=np.expm1(v[gene].mean()*np.log(2))*100,pos=int((v[gene]>0.).sum())))
 for k,X,y,Z in spheroids():
  w,u=scores(X)
  v=regress_many(w,y,Z);assert v is not None
  coverage.append(u.assign(serie=k,medida='esferoides'))
  sph.append(v.assign(serie=k))
 for k,var,X,y,Z in clinics():
  w,u=scores(X)
  coverage.append(u.assign(serie=k,medida=var))
  v=regress_many(w,y,Z);assert v is not None
  clinical.append(v.assign(serie=k,ajuste=var))
 sp=pd.concat(spatial,ignore_index=True);sp['serie']=sp.serie.astype(str)
 for ix in [sp.serie=='P_D',sp.serie!='P_D']:
  sp.loc[ix,'holm']=holm(sp.loc[ix,'p'])
 cv=pd.concat(coverage,ignore_index=True)
 ge=pd.DataFrame(each);ge['holm']=holm(ge.p)
 cl=pd.concat(clinical,ignore_index=True);sc=pd.concat(sph,ignore_index=True)
 for q in [cl,sc]:
  q['holm']=holm(q.p)
  for b_ in ['b','li','ls']:q['cambio_'+b_]=100*np.expm1(q[b_]*np.log(2.))
 ix=cl.ajuste.isin(['cel_sin','basico'])
 cl.loc[ix,'holm_prin']=holm(cl.loc[ix,'p'])
 for name,q in dict(principal=sp,cobertura=cv,genes=ge,clinica=cl,placas_pld3=sc,grupos=pd.DataFrame(by),raton=pd.DataFrame(decomp)).items():save(q,'pv_sub_hops_'+name)
 print(sp[sp.panel.isin(['HOPS','HOPS_ext_CORVET_ext','HOPS_enzimas','LAMP_enzimas','HOPS_LAMP','endosoma_enzimas','lisosoma_enzimas','HOPS_ATPasa1'])][['serie','panel','n','cambio_b','positivos','p','holm']].round(5).to_string(index=False),flush=True)
 print(cv.loc[(cv.medida=='zona')&cv.panel.isin(['HOPS','compartida','HOPS_ext','CORVET_ext','LAMP','enzimas']),['serie','panel','lista1']].to_string(index=False),flush=True)
 print(cl[ix&cl.perfil.eq('HOPS')][['serie','perfil','n','cambio_b','r','p','holm_prin']].round(5).to_string(index=False))
if __name__=='__main__':apply()
