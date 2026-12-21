from motores import *
def clean_design(df,x,y,adj):
 f=df.dropna(subset=[x,y]+adj)
 original=len(f)
 while True:
  good=[];M=np.ones((len(f),1))
  for col in adj:
   W=np.c_[M,f[col].to_numpy(float)]
   if np.linalg.matrix_rank(W)==M.shape[1]+1:
    good.append(col);M=W
  resid=1.-(M*np.linalg.pinv(M).T).sum(axis=1)
  if min(resid)>1.e-7:break
  assert original-len(f)<7
  f=f.loc[resid>1.e-7]
 # Any row perfectly determined by adjustment contributes no information about x.
 X=df.dropna(subset=[x,y]+adj)
 def slope(u,z):
  return np.linalg.lstsq(np.c_[np.ones(len(u)),u[z].to_numpy(float),u[x].to_numpy(float)],u[y].to_numpy(float),rcond=None)[0][-1]
 assert abs(slope(X,adj)-slope(f,good))<1.e-6
 return f,good,original
def lots(d,x,y,batch):
 out=[]
 for k in d.lote.unique():
  v=d[d.lote!=k].copy()
  refs=[u for u in batch if not u.endswith('_'+str(k)) and v[u].nunique()>1]
  lotes=pd.get_dummies(v.lote,drop_first=True,dtype=float,prefix='LOTE_')
  v=pd.concat([v,lotes],axis=1)
  adj=BASE+lotes.columns.tolist()
  if v.groupby('lote').mujer.nunique().max()==1:adj=[k for k in adj if k!='mujer']
  r=regress(v,x,y,adj)
  out.append(r['b'])
 return dict(lote_min=min(out),lote_max=max(out),lote_positivos=sum(s>0 for s in out),lotes=len(out))
def run():
 rows=[];cover=[];cov=[];assocs=[]
 weights_list,atlas=weights()
 save(atlas,'motor_celulas')
 for num in [3,5]:
  d,vals,bb,weights0,meta,raw=chicago(num)
  cover.append(weights0)
  profile=['motores','motores_iso','MYO5A','MYH10','MYH10_alt','MYH9','MYO5B','DLG4','GRIA1','GRIA2','ampas','NPTX2','VGF','sinapsis','mediana','NADK2','LRP1','NRN1','SV2A','SYP']+list(weights_list)+[z+'_media' for z in MAIN[1:]]
  use=[k for k in profile if k in d]
  for y in use:
   for x in use:
    cov.append(dict(fuente='S'+str(num),x=x,y=y,r=d[x].corr(d[y])))
  for group,df in [('alta',d[d.alta].copy()),('baja',d[~d.alta].copy()),('todas',d)]:
   for x in use:
    for mode in (['principal','otras','sinapsis','PSD95','mediana','grupo','extendido','sinapsis-PSD95','positivos','sin_lesion'] if x in MAIN+list(MOT) else ['principal']):
     adj=adjust(df,bb,mode)
     if not set(adj)<=set(df.columns):continue
     fd,ad0,n0=clean_design(df,x,'cog',adj)
     r=regress(fd,x,'cog',ad0)
     r['n_completos']=n0;r['omitidos_sin_informacion']=n0-len(fd)
     v=dict(fuente='S'+str(num),muestra=group,perfil=x,ajuste=mode,**r)
     if x in MAIN+list(MOT) and mode=='principal':
      v.update(lots(df,x,'cog',bb))
      v['p_perm']=permblocked(df,x,'cog',adj,N=19999 if x in MAIN and group=='alta' and num==3 else 4999)
     rows.append(v)
   for x in ['motores','MYO5A','MYH10','MYH10_alt','MYH9','MYO5B','NADK2']:
    if x not in df:continue
    for y in ['ampas','DLG4','GRIA1','GRIA2','sinapsis','SYP','LRP1']:
     if y not in df:continue
     for mode in ['principal','sinapsis','sinapsis-PSD95']:
      adj=adjust(df,bb,mode)
      if y in adj:continue
      r=regress(df,x,y,adj)
      assocs.append(dict(fuente='S'+str(num),muestra=group,perfil=x,y=y,ajuste=mode,**r))
  print(num,'ok',flush=True)
 a=pd.DataFrame(rows)
 save(a,'motor_chicago');save(pd.concat(cover),'motor_pesos');save(cov,'motor_corr')
 b=pd.DataFrame(assocs)
 b['q_global']=bh(b.p)
 save(b,'motor_cruces')
 main=a.query("fuente=='S3' and muestra=='alta' and ajuste=='principal' and perfil in @MAIN").copy()
 assert len(main)==3
 main['holm_perm']=holm(main.p_perm);main['holm']=holm(main.p)
 save(main,'motor_principal')
 print(report(main,'perfil n b li ls p holm p_perm holm_perm r mejora lote_positivos'))
 print(report(a.query("fuente=='S3' and muestra=='alta' and ajuste=='principal'"),'perfil r p mejora',3))
if __name__=='__main__':run()
