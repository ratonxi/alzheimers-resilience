from datos import *
def sens():
 M=pop
 v=np.arange(len(M));rows=[]
 datasets=[('principal',v,full,.1,'N','V'),('demografia',v,full[:3]+['der'],.1,'N','V'),('estadios',v,core+['der'],.1,'N','V'),('sin_otras',v,core+['der']+qcols,.1,'N','V'),('sin_SA',v[M.sa==0],full,.1,'N','V'),('sin_LATE3',v[M.late<3],full,.1,'N','V'),('adnc',v[M.adnc>=2],full,.1,'N','V'),('seguimiento',v,full+['visitas','anos_visitas','meses'],.1,'N','V'),('ultimo36',v[M.meses<=36],full,.1,'N','V'),('corteza',v,full+['vol_CTX'],.1,'N','V'),('hemisferio',v,full+['comun'],.1,'N','V'),('integridad',v,full+['pmi','ph','rin'],.1,'N','V'),('penal_mayor',v,full,.5,'N','V'),('penal_menor',v,full,.025,'N','V'),('lineal',v,full,.1,'Nraw','Vraw'),('relativo',v,full,.1,'Ncoef','pct'),('mediana',v,full,.1,'Nmed','V'),('solo_hip',v,full,.1,'neu_HIP','V'),('sin_hip',v,full,.1,'N3','V')]
 for name,idx,adj,l,n,volname in datasets:
  f=M.iloc[idx]
  H=matrix(f,adj,lam=l)
  F=matrix(f,adj+[n],lam=l);G=matrix(f,adj+[volname],lam=l);B=matrix(f,adj+[n,volname],lam=l)
  for tgt in ['casi','memoria']:
   y=f[tgt].to_numpy()
   rows.append(dict(version=name,variable=tgt,n=len(f),neu=gain(y,H,F),vol=gain(y,H,G),juntos=gain(y,H,B),parcial_N=partial(y,f[n],des(f,adj))[0],parcial_V=partial(y,f[volname],des(f,adj))[0]))
 r=pd.DataFrame(rows)
 write(r,'sensibilidad');print(r[r.variable=='casi'].round(3).to_string(index=False),flush=True)
 g=[]
 for label,idx in [('todos',a.index),('sin_SA',a.index[a.sa==0]),('adnc',a.index[a.adnc>=2])]:
  f=a.loc[idx];cov=[k for k in full if k!='der']
  H=matrix(f,cov);F=matrix(f,cov+['N'])
  for tgt in ['casi','memoria']:
   y=f[tgt].to_numpy()
   g.append(dict(version=label,variable=tgt,n=len(f),neu=gain(y,H,F),r=partial(y,f.N,des(f,cov))[0]))
 write(pd.DataFrame(g),'solo_histologia')
def separate():
 f=pop
 key=['N','neu_HIP','neu_MTG','neu_DFC','neu_STG','area_MTG','tam','nuc','V','vol_MTG','vol_STG','vol_CTX','vol_ERC','vol_V1','vol_WM']
 df=[];C=des(f,full);base=matrix(f,full)
 for k in key:
  h=matrix(f,full+[k])
  for tgt in ['casi','memoria']:
   u=f[tgt].values;r,p=partial(u,f[k],C)
   li,ls=ci(r,len(u)-np.linalg.matrix_rank(C)-1)
   rho=stats.spearmanr(u,f[k]).statistic
   df.append(dict(senal=k,variable=tgt,n=len(f),r_bruta=np.corrcoef(u,f[k])[0,1],rho=rho,r_parcial=r,li=li,ls=ls,p=p,ganancia=gain(u,base,h)))
 q=pd.DataFrame(df);q['q_fdr']=adjust(q.p,'fdr_bh')
 write(q,'senales');print(q.nsmallest(4,'p').round(3).to_string(index=False))
 rows=[]
 for t in ['todos','sin_SA','intermedia_alta']:
  sub=f if t=='todos' else f[f.sa==0] if t=='sin_SA' else f[f.adnc>=2]
  for k,j in [('V','neu_HIP'),('vol_MTG','neu_MTG'),('vol_STG','neu_STG'),('neu_HIP','neu_MTG'),('neu_HIP','neu_DFC'),('V','N'),('vol_CTX','N')]:
   rho,p=stats.spearmanr(sub[k],sub[j])
   rng=np.random.default_rng(815)
   ix=rng.integers(len(sub),size=(3000,len(sub)))
   rk=lambda col:stats.rankdata(sub[col].to_numpy()[ix],axis=1)-.5*(len(sub)+1)
   aa=rk(k);bb=rk(j);cor=(aa*bb).sum(1)/np.sqrt((aa*aa).sum(1)*(bb*bb).sum(1))
   li,ls=np.quantile(cor,[.025,.975])
   rows.append(dict(version=t,n=len(sub),primera=k,segunda=j,rho=rho,p=p,li=li,ls=ls))
 s=pd.DataFrame(rows);write(s,'concordancia')
 print(s[s.primera=='V'].round(3).to_string(index=False))
if __name__=='__main__':sens();separate()
