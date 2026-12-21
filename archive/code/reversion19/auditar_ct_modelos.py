"""Células humanas y ratones. Comparaciones de sensibilidad sobre datos depositados."""
from auditar_ct import *

def viability(d,folder):
 assert len(d)==54 and d.Line.nunique()==1 and d.Exp.nunique()==3
 assert (d.Objects==d.DAPITUNEL+d.DAPI+d.TUNEL).all()
 np.testing.assert_allclose(d.Toxicity,100*d.DAPITUNEL/d.Objects,atol=5.e-9,rtol=0.)
 assert d.Channel.value_counts().to_dict()=={'DAPI':27,'TUNEL':27}
 assert d.Sequence_name.str.replace(r'_(DAPI|TUNEL)\.tif$','',regex=True).nunique()==27
 s=d.loc[d.Channel=='DAPI'].copy();g=s.groupby(['Exp','Treatment'])
 assert g.size().eq(3).all() and s.TUNEL.eq(0).all()
 tar={'cuenta_mediana':g.DAPITUNEL.median(),'cuenta_media':g.DAPITUNEL.mean(),'objetos_media':g.Objects.mean(),'objetos_mediana':g.Objects.median(),'porcentaje_mediano':g.Toxicity.median(),'porcentaje_medio':g.Toxicity.mean(),'porcentaje_sumas':100*g.DAPITUNEL.sum()/g.Objects.sum()}
 signs=np.asarray(list(itertools.product([-1,1],repeat=3)))
 rows=[]
 for lab,x in tar.items():
  t=x.unstack()
  for a,b in [('Ab+','Ab-'),('Ab+','Media'),('Ab-','Media')]:
   v=(t[a]-t[b]).to_numpy();assert len(v)==3
   per=signs@v/3
   rows.append(dict(prueba=lab,grupo=a,referencia=b,exp=3,media1=t[a].mean(),media2=t[b].mean(),diferencia=v.mean(),positivos=sum(v>0),minimo=v.min(),maximo=v.max(),p_exacto=np.mean(abs(per)>=abs(v.mean())-1.e-10)))
 save(pd.DataFrame(rows).rename(columns={'exp':'experimentos'}),'viabilidad',folder)
 return pd.DataFrame(rows)

@lru_cache(None)
def binary(n,r):
 out=np.zeros((math.comb(n,r),n))
 for i,u in enumerate(itertools.combinations(range(n),r)):out[i,list(u)]=1
 return out
@lru_cache(None)
def paired(nf,nm,tf,tm):
 a=binary(nf,tf);b=binary(nm,tm)
 return np.column_stack((np.repeat(a,len(b),axis=0),np.tile(b,(len(a),1))))
def effect(x,y,sex):
 x=x.astype(float)
 w=x.copy()
 for s in np.unique(sex):w[sex==s]-=x[sex==s].mean()
 if abs(w@x)<1e-10:return np.nan
 return w@y/(w@x)
def one_test(d,name,subgroup):
 q=d.loc[d[name].notna()].sort_values(['sex','arm'])
 y=q[name].to_numpy(dtype=float);x=q.arm.to_numpy(dtype=bool);sex=q.sex.to_numpy()
 f=sex=='f';m=sex=='m';na=x.sum();nb=(~x).sum()
 assert na>=2 and nb>=2 and (f|m).all()
 a=y[x].mean();b=y[~x].mean();n1=sum(x&f);n2=sum(x&m)
 perm=paired(int(f.sum()),int(m.sum()),int(n1),int(n2))
 w=perm-perm.mean(axis=0)
 beta=effect(x,y,sex)
 den=np.sum(w**2,axis=1)
 assert np.allclose(den,den[0])and den.min()>0 and np.isfinite(beta)
 vals= w@y/den
 p=(abs(vals)>=abs(beta)-max(1.,abs(beta))*1e-10).mean()
 om=[]
 for i in range(len(x)):
  ix=np.arange(len(x))!=i
  om.append(effect(x[ix],y[ix],sex[ix]))
 v=[]
 for z in [f,m]:
  if not (x[z].any() and not x[z].all()):v.append(np.nan)
  else:v.append(y[z&x].mean()-y[z&~x].mean())
 return dict(grupo=subgroup,variable=name,n_tratado=na,n_control=nb,hembras_tr=n1,hembras_co=sum(f)-n1,media_tr=a,media_co=b,bruta=a-b,hembras=v[0],machos=v[1],ajustada=beta,omite_min=np.nanmin(om),omite_max=np.nanmax(om),n_omite=sum(np.isfinite(om)),permutaciones=len(perm),p_sexo=p)
@lru_cache(None)
def perms(n,split):
 p=itertools.product(itertools.permutations(range(split)),itertools.permutations(range(split,n)))
 return np.array([a+b for a,b in p],dtype=np.int16)
def assoc(t,k,v,cut,mode,sex=False):
 d=t[[k,v,'sex']].dropna().sort_values(['sex',k])
 n=len(d);n0=int((d.sex=='f').sum())if sex else 0
 x=d[k].to_numpy();y=d[v].to_numpy()
 if mode=='Spearman':x=stats.rankdata(x);y=stats.rankdata(y)
 s=d.sex.to_numpy()if sex else np.zeros(n)
 def resid(z,sexes):
  return z-np.array([z[sexes==k].mean()for k in sexes])
 def corr(u,v,ss):
  u=resid(u,ss);v=resid(v,ss);nu=np.linalg.norm(u);nv=np.linalg.norm(v)
  return u@v/(nu*nv)if nu>1e-10 and nv>1e-10 else np.nan
 point=corr(x,y,s);keep=np.isfinite(point)
 if not keep:return None
 pm=perms(n,n0);u=resid(x,s);w=resid(y,s)
 norm=np.linalg.norm(u)*np.linalg.norm(w)
 values=u[pm]@w/norm
 hit=(abs(values)>=abs(point)-1e-10).sum()
 df=n-2-int(sex and n0>0 and n0<n)
 p=0 if abs(point)>=1 else 2*stats.t.sf(abs(point)*np.sqrt(df/(1-point**2)),df)
 om=[]
 for i in range(n):
  ix=np.arange(n)!=i
  u=x[ix];vv=y[ix]
  if mode=='Spearman':u=stats.rankdata(u);vv=stats.rankdata(vv)
  om.append(corr(u,vv,s[ix]))
 return dict(grupo=cut,medida=v,exposicion=k,modelo=mode,ajusta='sexo'if sex else 'nada',n=n,r=point,p_t=p,extremos=hit,permutaciones=len(values),p_permutacion=hit/len(values),omite_min=np.nanmin(om),omite_max=np.nanmax(om))
def correlations(d):
 out=[]
 for label,w in [('tratados',d[d.arm]),('mas80',d[d.RO>80])]:
  for v in ['Fret_Positive','fraccion_objetos']:
   for k in ['RO','brain_CT1812']:
    for sex in [False,True]:
     for mode in ['Pearson','Spearman']:
      x=assoc(w,k,v,label,mode,sex)
      if x is not None:out.append(x)
 return pd.DataFrame(out)

def mice(d,r,a,folder):
 c=d.dropna(subset=['treatment']).copy()
 assert len(d)==47 and len(c)==40 and c.Case.nunique()==18 and c.Image_name.nunique()==40
 key=['sex','treatment','RO_type','RO','brain_CT1812','NestingDay1','NestingDay15','NestingDay29','NestingChange0_28']
 assert c.groupby('Case')[key].nunique().eq(1).all().all()
 t=c.groupby('Case')[key].first()
 assert np.all(t.NestingChange0_28==t.NestingDay29-t.NestingDay1)
 t['arm']=t.treatment=='CT1812';assert t.arm.sum()==10 and np.all(t.RO.gt(80)==t.RO_type.eq('more80'))
 t['nidos_15']=t.NestingDay15-t.NestingDay1
 t['nidos_final']=t.NestingChange0_28
 t['campos']=c.groupby('Case').size();t['con_fret']=c.groupby('Case').Fret_Positive.count()
 t['objetos_campo']=c.groupby('Case').possible_fret_objects.mean()
 t['objetos_total']=c.groupby('Case').possible_fret_objects.sum()
 y=c[c.Fret_Positive.notna()].copy()
 assert len(y)==35 and y.Case.nunique()==17 and c.possible_fret_objects.eq(0).sum()==4
 num=y.Fret_Positive*y.possible_fret_objects/100
 assert (num.round()-num).abs().max()<2.e-8
 y['hits']=num.round()
 t['Fret_Positive']=y.groupby('Case').Fret_Positive.mean()
 t['fraccion_objetos']=100*y.groupby('Case').hits.sum()/y.groupby('Case').possible_fret_objects.sum()
 t['fret_mediana']=y.groupby('Case').Fret_Positive.median()
 mapping={'PSD95_density':'PSD95_den','TMEM97_density':'TMEM97','Abeta_density':'Abeta','PSD95_with_TMEM97':'PSD95_with_TMEM97','PSD95_with_Abeta':'PSD95_with_abeta1','PSD95_with_TMEM97_and_Abeta':'PSD95_with_abeta_and_TMEM97'}
 names=['Fret_Positive','fraccion_objetos','fret_mediana','nidos_15','nidos_final','NestingDay1','NestingDay29','campos','con_fret','objetos_campo','objetos_total']
 assert r.shape[0]==155 and r.Case.nunique()==13 and r.Image_name.nunique()==31
 assert set(r.Case)==set(t.index[(~t.arm)|(t.RO>80)])
 spatial={}
 for col,pre in mapping.items():
  g=c.groupby('Case')[col]
  t[col]=g.mean();t[col+'_mediana']=g.median()
  names.extend([col,col+'_mediana'])
  for dist in [10,20,30,40,50]:
   x=c.set_index('Image_name')[pre+'_'+str(dist)]
   v=r[r.plaque_distance==dist].set_index('Image_name')[col]
   assert v.index.nunique()==31 and set(v.index)==set(r.Image_name)
   np.testing.assert_allclose(x.reindex(v.index),v,rtol=1.e-7,atol=1.e-8)
   spatial[col+'_'+str(dist)]=c.groupby('Case')[pre+'_'+str(dist)].mean()
  spatial[col+'_10menos50']=spatial[col+'_10']-spatial[col+'_50']
 t=t.join(pd.DataFrame(spatial))
 names.extend(spatial)
 assert a.shape[0]==21 and a.Case.isin(t.index).all()
 for lab in ['ThioS_burden','GFAP_burden']:
  u=a.pivot(columns='Region',values=lab,index='Case')
  u['hipocampo_menos_corteza']=u.Hippocampus-u.cortex
  for col in u:
   t[lab+'_'+col]=u[col]
   names.append(lab+'_'+col)
 rows=[];base=[]
 for label,w in [('todos',t),('mas80',t[(~t.arm)|(t.RO>80)]),('hasta80',t[(~t.arm)|(t.RO<=80)])]:
  rows.extend(one_test(w,k,label)for k in names if w.loc[w.arm,k].count()>=2)
 for tag,u in t.groupby('RO_type'):
  base.append(dict(grupo=tag,n=len(u),con_fret=u.Fret_Positive.count(),n_f=(u.sex=='f').sum(),n_m=(u.sex=='m').sum(),minimo=u.RO.min(),maximo=u.RO.max(),campos=u.campos.sum(),validos=u.con_fret.sum(),objetos=u.objetos_total.sum(),animales_media=u.Fret_Positive.mean(),animales_de=u.Fret_Positive.std(),por_objetos=u.fraccion_objetos.mean()))
 out=pd.DataFrame(rows);out['p_holm_grupo']=out.groupby('grupo').p_sexo.transform(holm)
 out['p_holm_global']=holm(out.p_sexo)
 res=correlations(t)
 for k,v in dict(raton=out,cobertura=base,asociacion=res).items():save(v,k,folder)
 return out,res,pd.DataFrame(base)
