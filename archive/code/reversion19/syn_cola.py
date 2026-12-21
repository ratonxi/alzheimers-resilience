from syn_local import *
COLA=['CD47','GATM','PARK7','CK','VAMP2','CASP3','Ab42','pSyn','APOE','GAD65','VGLUT','SNAP25','CD56','PRKN','BIN1','GAMT','SLC6A8','NT3']
OTROS=[k for k in AUX if k not in COLA]
def features(v,names=COLA):
 out=[];profiles=[]
 rawx=v[:,NAMES.index('pTau')]
 for modo in ['rango','asinh']:
  D=controls(v,modo)
  D['ref']=st(sum(D[k] for k in OTROS))
  H=CTRL+['ref'];Znames=list(D)
  p=np.column_stack(list(D.values()))
  Znames.extend([k+'2' for k in H]);p=np.column_stack([p]+[D[k]**2-np.mean(D[k]**2) for k in H])
  n=len(p);r=p.T@p/(n-1)
  outcomes=[Znames.index(k) for k in names]
  for label,h in [('tipo',CTRL[1:]),('total',CTRL),('ref',H)]:
   for j,name in zip(outcomes,names):
    ix=[Znames.index(k) for m in h if m!=name for k in [m,m+'2']]
    corr,b=rho(r,Znames.index('pTau'),j,ix)
    out.append(dict(y=name,modo=modo,ajuste=label,coef=corr))
   if modo!='rango' or label=='tipo':continue
   outcomes2=[k for k in outcomes if Znames[k] not in H]
   ix=[Znames.index(k) for m in h for k in [m,m+'2']]
   B=np.linalg.pinv(r[np.ix_(ix,ix)],hermitian=True)@r[np.ix_(ix,outcomes2)]
   L=p[:,outcomes2]-p[:,ix]@B
   cuts=[0]+[np.quantile(rawx,q) for q in [.90,.95,.98,.995,.999]]
   cond=[(rawx>cuts[3],(rawx>0)&(rawx<=cuts[3]),'p98'),(rawx>1.,(rawx>0)&(rawx<=1.),'uno'),(rawx>cuts[4],(rawx>cuts[2])&(rawx<=cuts[4]),'p995'),(rawx>0,rawx==0,'positivo')]
   for m in range(6):
    a=rawx>cuts[m];a=a&(rawx<=cuts[m+1]) if m<5 else a
    cond.append((a,rawx==0,'intervalo'+str(m)))
   for a,g,analisis in cond:
    if min(a.sum(),g.sum())<15:continue
    f=L[a].mean(axis=0);e=L[g].mean(axis=0)
    for k,i in enumerate(outcomes2):
     profiles.append(dict(analisis=analisis,ajuste=label,y=Znames[i],n1=a.sum(),n0=g.sum(),coef=f[k]-e[k],e1=f[k],e0=e[k],dif_tau=rawx[a].mean()-rawx[g].mean()))
  del D,p
 return pd.DataFrame(out),pd.DataFrame(profiles)
def main():
 t=metadata()
 f=t[t.lado.eq('pre')&t.grupo.ne('tecnico')&t.region.isin(['BA9','Hipp','DLCau'])]
 for i,d in enumerate(f.itertuples(index=False)):
  dest=S/(d.md5+'.extra.parquet');sec=S/(d.md5+'.cola.parquet')
  if dest.exists() and sec.exists():continue
  out,prof=features(syn(d))
  out.assign(l=d.l).to_parquet(dest,index=False);prof.assign(l=d.l).to_parquet(sec,index=False)
  if i%10==0:print(i,flush=True)
 print('Archivos',len(f))
if __name__=='__main__':main()
