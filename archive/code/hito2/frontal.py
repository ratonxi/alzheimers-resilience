from datos import *
def frontal():
 f=a.copy()
 v=pd.read_csv(d/'visitas.csv').dropna()
 sl=v.groupby('id').apply(lambda r:stats.linregress(r.anos,r.memoria_visita).slope)
 f['memoria_bruta']=f.id.map(sl)
 ix=f.index
 cl=core+other
 k='tau_DFC'
 f['tau_otra']=f[['tau_HIP','tau_MTG','tau_STG']].mean(axis=1)
 f['tau_original']=z[k]
 f['dens_log']=np.log(z.dens_at8_DFC)
 f['por_nucleo']=np.log(z.dens_at8_DFC/z.nucleo_DFC)
 rows=[]
 for label,idx,adj,test in [('completa',ix,cl,k),('sin_SA',ix[f.sa==0],cl,k),('adnc',ix[f.adnc>=2],cl,k),('ventana_36',ix[f.meses<=36],cl,k),('seguimiento',ix,cl+['meses','visitas','anos_visitas'],k),('sin_late3',ix[f.late<3],cl,k),('escala_original',ix,cl,'tau_original'),('otras_tau',ix,cl+['tau_otra'],k),('otras_siete',ix,cl+[col for col in qcols if col!=k],k),('con_RM',ix[f.der.notna()],cl+['der'],k),('densidad_at8',ix,cl,'dens_log'),('por_nucleo',ix,cl,'por_nucleo'),('con_anatomia',ix[f.der.notna()],cl+['N','V','der'],k)]:
  tt=f.loc[idx];C=des(tt,adj);H=matrix(tt,adj);B=matrix(tt,adj+[test])
  for tgt in ['casi','memoria','memoria_bruta']:
   y=tt[tgt].to_numpy()
   r,p=partial(y,tt[test],C)
   rows.append(dict(version=label,variable=tgt,n=len(tt),r=r,p=p,mejora=gain(y,H,B)))
 df=pd.DataFrame(rows)
 print(df[(df.variable=='memoria')|(df.version=='completa')].round(4).to_string(index=False));write(df,'frontal')
 # Alternative slopes were not used to select DFC. No separate post-hoc discovery claim.
def adicionales():
 m=pd.read_csv(d/'otros_donantes.csv')
 arr=m.dropna(subset=['memoria_cruda'])
 rng=np.random.default_rng(42)
 rows=[]
 for k in ['tau_DFC','tau_MTG','tau_STG','tau_HIP']:
  x=stats.rankdata(arr[k]);x-=x.mean()
  y=stats.rankdata(arr.memoria_cruda);y-=y.mean()
  rho=x@y/np.linalg.norm(x)/np.linalg.norm(y)
  perm=rng.permuted(np.broadcast_to(x,(49999,len(x))),axis=1)@y/np.linalg.norm(x)/np.linalg.norm(y)
  rows.append(dict(marca=k,n=len(x),rho=rho,p=(1+sum(abs(perm)>=abs(rho)-1e-10))/50000))
 r=pd.DataFrame(rows);r['holm']=adjust(r.p)
 print(r.round(3).to_string(index=False));write(r,'frontal_otros')
if __name__=='__main__':frontal();adicionales()
