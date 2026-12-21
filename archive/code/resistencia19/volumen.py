"""Valor adicional tras el ajuste por volumetría post mortem. Ninguna variable por persona sale del proceso."""
from comun import P,ids,read,save,B,R,np,pd,stats,hashlib
from calibrar import features,sources,base,tissue,learn,evaluate
from xy_contrastes import data_xy
from rosmap_sst import matrix,single
from externos_tejido import holm
from python_calamine import CalamineWorkbook
VOLS=['resto','temporal','hipocampo']
COV=base+['derecho']
def volumen():
 path='tablas/sea-ad_cohort_mri_volumetrics.xlsx'
 p=B/'sea'/path
 ref=read(B/'sea'/'descargas.tsv').set_index('ruta').loc[path]
 assert hashlib.sha256(p.read_bytes()).hexdigest()==ref.sha256
 save(pd.DataFrame([dict(archivo=p.name,sha256=ref.sha256,url=ref.origen,bytes=p.stat().st_size)]),'mri_fuente')
 data=CalamineWorkbook.from_path(str(p)).get_sheet_by_index(0).to_python()
 df=pd.DataFrame(data[1:],columns=data[0]).set_index('Donor ID').apply(pd.to_numeric,errors='coerce')
 assert len(df)==84 and df.index.is_unique and set(df.index)==set(P['Donor ID']) and df.columns.is_unique
 def hemi(k):
  t=df.loc[:,df.columns.str.startswith(k+' ')].copy()
  t.columns=t.columns.str.slice(len(k)+1)
  assert t.shape[1]==75 and set(t.notna().sum(axis=1).unique())=={75,0}
  return t
 L,U=hemi('Left'),hemi('Right')
 assert set(L.columns)==set(U.columns)
 assert not (L.notna().any(axis=1)&U.notna().any(axis=1)).any()
 z=L.combine_first(U)
 z['derecho']=U.notna().any(axis=1).astype(int);z=z.dropna()
 assert len(z)==79 and z.derecho.sum()==46
 z.index=z.index.map(pd.Series(P.index,index=P['Donor ID']))
 z['corteza']=z['Hemisphere Cortex Volume']
 z['MT']=z['Middle Temporal Cortex Volume']
 z['HIP']=z['Hippocampus Volume']
 assert (z.corteza>z.MT).all() and (z[['MT','HIP']]>0).all().all()
 z['resto']=np.log(z.corteza-z.MT)
 z['temporal']=np.log(z.MT)
 z['hipocampo']=np.log(z.HIP)
 return z
def conjunto():
 a=volumen()
 q=read(R/'partes_valores_ARN.tsv').query("grupo=='RNA_pred' and tipo=='Sst'").set_index('id')
 assert len(q)==82
 x={k:features(h) for k,h in sources().items()}
 f=P.join(a).copy()
 f['tau']=f.loc[q.index,'tau_MTG'].rank(pct=True)
 for name in ['ARN','ATAC']:
  f[name]=x[name].Sst
  f['razon_'+name]=x[name].razon
 f['marcador']=np.log(q.detection)
 f['fraccion']=np.log(q.f)
 _,_,st,*_=tissue()
 train=st.index.difference(ids)
 assert len(train)==14
 inputs=f[['ARN','ATAC']].loc[train]
 model=learn(np.column_stack([inputs,np.log(st.loc[train,'Sst'])]),'dual')
 w=read(R/'calibrar_pesos.tsv').query("objetivo=='dens_s' and modelo=='dual'").iloc[0]
 assert np.allclose(np.concatenate([m.ravel() for m in model]),w[['media_ARN','media_ATAC','de_ARN','de_ATAC','media_imagen','beta_ARN','beta_ATAC']].to_numpy(float),atol=2e-8,rtol=0.)
 f['puntuacion']=evaluate(model,f[['ARN','ATAC']].to_numpy())[:,0]
 ref=single(f.loc[ids],f.loc[ids,'puntuacion'],base,'memoria')
 orig=read(R/'calibrar_memoria.tsv').query("objetivo=='dens_s' and modelo=='dual' and muestra=='todas' and variable=='memoria' and medida=='indice'").iloc[0]
 assert all(abs(ref[k]-orig[k])<1.e-8 for k in ['r','mejora','rmse','rmse0','p'])
 t=f.loc[ids].dropna(subset=['derecho']).copy()
 assert len(t)==43 and t[base+['derecho']+VOLS+['puntuacion','memoria','casi','marcador','tau']].notna().all().all()
 return a,f,t
def boot(d,x,y,terms,Bt=9999):
 M=matrix(d,terms)
 X=d[[x,y]].to_numpy()
 def corr(ix):
  a=M[ix];b=X[ix]
  ok=np.linalg.matrix_rank(a)==a.shape[-1]
  assert ok.mean()>.90
  a=a[ok];b=b[ok]
  v=b-a@(np.linalg.pinv(a)@b)
  v/=np.linalg.norm(v,axis=1,keepdims=True)
  return (v[:,:,0]*v[:,:,1]).sum(axis=1)
 ix=np.arange(len(d))
 loo=corr(np.stack([ix[ix!=i] for i in ix]))
 rng=np.random.default_rng(814371)
 draws=np.concatenate([corr(rng.integers(0,len(d),size=(min(250,Bt-i),len(d)))) for i in range(0,Bt,250)])
 assert np.isfinite(draws).all() and len(loo)==len(d)
 lo,hi=np.quantile(draws,[.025,.975])
 return dict(validas=len(draws),r_li=lo,r_ls=hi,min_omite=loo.min(),max_omite=loo.max())
def ajustar(d,x,y,terms,extra=False):
 a=single(d,d[x],terms,y)
 if extra:a.update(boot(d,x,y,terms))
 return a
def bloque(d,y,terms,xvars):
 n=len(d);var=d[y].to_numpy()
 def pred(c):
  m=matrix(d,c)
  assert np.linalg.matrix_rank(m)==m.shape[1]
  inv=np.linalg.pinv(m)
  e=(var-m@(inv@var))/(1.-np.sum(m*inv.T,axis=1))
  assert np.allclose(e,np.array([var[i]-m[i]@np.linalg.lstsq(np.delete(m,i,axis=0),np.delete(var,i),rcond=None)[0] for i in range(n)]))
  return e
 e0=pred(terms);e1=pred(terms+xvars)
 rm0,rm1=[np.sqrt(np.mean(k**2)) for k in (e0,e1)]
 return dict(n=n,rmse0=rm0,rmse=rm1,mejora=100*(1.-rm1/rm0),fav=int((abs(e1)<abs(e0)).sum()),mae0=np.abs(e0).mean(),mae=np.abs(e1).mean())
def primarias(d):
 entries=[]
 for y,a in [('memoria',COV+VOLS),('temporal',COV+['resto','hipocampo'])]:
  entries.append(dict(objetivo=y,**ajustar(d,'puntuacion',y,a,True)))
 t=pd.DataFrame(entries);t['p_holm']=holm(t.p)
 save(t,'mri_principal')
 print(t[['objetivo','n','r','r_li','r_ls','p','p_holm','mejora','fav','min_omite','max_omite']].round(5).to_string(index=False),flush=True)
def controles(d):
 rows=[];bl=[]
 for y in ['memoria','casi']:
  for sig in ['puntuacion','ARN','ATAC','razon_ARN','razon_ATAC','marcador','fraccion']:
   for tag,terms in [('base',base),('lado',COV),('resto',COV+['resto']),('local',COV+['resto','temporal']),('volumen',COV+VOLS),('tau_local',COV+VOLS+['tau'])]:
    rows.append(dict(resultado=y,medida=sig,ajuste=tag,lado='ambos',**ajustar(d,sig,y,terms)))
   for side,b in d.groupby('derecho'):
    if len(b)>=12:
     rows.append(dict(resultado=y,medida=sig,ajuste='volumen',lado='der' if side else 'izq',**ajustar(b,sig,y,base+VOLS)))
  for name,k,xs in [('solo_volumen',COV,VOLS),('tras_puntuacion',COV+['puntuacion'],VOLS),('solo_puntuacion',COV,['puntuacion']),('tras_volumen',COV+VOLS,['puntuacion']),('conjunto',COV,VOLS+['puntuacion'])]:
   bl.append(dict(resultado=y,orden=name,**bloque(d,y,k,xs)))
 f=pd.DataFrame(rows);f['q']=stats.false_discovery_control(f.p.values)
 save(f,'mri_ajustes')
 save(pd.DataFrame(bl),'mri_bloques')
def regiones(d):
 rows=[]
 cols=[k for k in d if k.endswith(' Cortex Volume') and k!='Hemisphere Cortex Volume']+['Hippocampus Volume']
 assert len(cols)==34
 for c in cols:
  u=d[d[c]>0].copy()
  u['vol_region']=np.log(u[c]);u['corteza_sin']=np.log(u.corteza if c=='Hippocampus Volume' else u.corteza-u[c])
  for y in ['memoria','puntuacion']:
   rows.append(dict(region=c,resultado=y,**ajustar(u,'vol_region',y,COV+['corteza_sin'])))
 k=pd.DataFrame(rows)
 k['q']=stats.false_discovery_control(k.p.values)
 k['orden']=k.groupby('resultado').p.rank(method='min').astype(int)
 save(k,'mri_regiones')
 print(k.query("region=='Middle Temporal Cortex Volume' or orden==1")[['region','resultado','r','orden','p','q']].round(5).to_string(index=False),flush=True)

def anatomia(f):
 d=f.dropna(subset=['derecho','marcador','tau']).copy()
 t=[]
 for sig in ['marcador','fraccion','temporal','hipocampo']:
  for ajuste,terms in [('basico',['edad','mujer','derecho']),('resto',['edad','mujer','derecho','resto']),('volumen',['edad','mujer','derecho']+VOLS)]:
   if sig in terms:continue
   v=ajustar(d,'tau',sig,terms)
   changes=100*np.expm1(.5*np.array([v['coef'],v['li']/v['sd_x'],v['ls']/v['sd_x']]))
   t.append(dict(medida=sig,ajuste=ajuste,cambio=changes[0],cambio_li=changes[1],cambio_ls=changes[2],**v))
 save(pd.DataFrame(t),'mri_tau')
 q=[];u=data_xy()
 for subset,name,g,s in u:
  if s is None:continue
  t=f.loc[s.index].dropna(subset=['derecho']).copy()
  for v in ['Sst','Lamp5']:
   t['densidad']=np.log(s[v])
   for terms,tag in [([],'bruta'),(['edad','mujer','derecho','resto'],'ajustada')]:
    q.append(dict(cortes=subset,etiqueta=name,medida=v,ajuste=tag,**ajustar(t,'temporal','densidad',terms)))
 save(pd.DataFrame(q),'mri_cortes')
 rows=[]
 for group,which in [('cohorte',f.index),('memoria',ids),('ARN',f.index[f.marcador.notna()]),('imagen',next(s.index for sub,name,g,s in u if sub=='exacta'))]:
  b=f.loc[which]
  rows.append(dict(grupo=group,total=len(which),izquierdo=int(b.derecho.eq(0).sum()),derecho=int(b.derecho.eq(1).sum()),sin_volumen=int(b.derecho.isna().sum())))
 save(pd.DataFrame(rows),'mri_cobertura')
if __name__=='__main__':
 a,f,t=conjunto()
 print('Con resonancia para trayectoria',len(t),flush=True)
 primarias(t);controles(t);regiones(t);anatomia(f)
