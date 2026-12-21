from datos import *
def controls():
 m=pop.copy()
 vis=pd.read_csv(d/'visitas.csv').dropna()
 sl=vis.groupby('id').apply(lambda r:stats.linregress(r.anos,r.memoria_visita).slope)
 m['mem_raw']=m.id.map(sl)
 assert m.mem_raw.notna().all()
 mx=m.vol_ERC.idxmin()
 v=np.arange(len(m))
 tests=[('principal',v,full),('sin_minimo_ERC',v[v!=mx],full),('sin_SA',v[m.sa==0],full),('ventana_36',v[m.meses<=36],full),('adnc',v[m.adnc>=2],full),('con_vol_neu',v,full+['N','V']),('seguimiento',v,full+['meses','visitas','anos_visitas']),('tamano_hemisferio',v,full+['comun']),('tecnica',v,full+['ph','pmi','rin'])]
 rows=[]
 for name,ids,adj in tests:
  s=m.loc[ids]
  H=matrix(s,adj)
  for k,tgt in [('vol_ERC','casi'),('area_MTG','memoria'),('area_MTG','mem_raw')]:
   F=matrix(s,adj+[k])
   c=des(s,adj)
   y=s[tgt].to_numpy()
   r,p=partial(y,s[k],c)
   rows.append(dict(version=name,sen=k,variable=tgt,n=len(s),r=r,p=p,mejora=gain(y,H,F)))
 t=pd.DataFrame(rows);write(t,'dos_senales')
 print(t[(t.variable!='mem_raw')|(t.version=='principal')].round(4).to_string(index=False))
 # Data-sensitive choices, therefore exploratory only. Check rank/original vs. log.
 outp=[]
 for k,tgt in [('vol_ERC','casi'),('area_MTG','memoria')]:
  for trans in ['log','original','rangos']:
   p=m.copy();g=z[z.der.notna()].reset_index(drop=True)
   if trans=='log':p[k]=np.log(g[k])
   if trans=='original':p[k]=g[k].values
   if trans=='rangos':p[k]=stats.rankdata(g[k])
   r,pr=partial(p[tgt],p[k],des(p,full));gg=gain(p[tgt].values,matrix(p,full),matrix(p,full+[k]))
   outp.append(dict(variable=tgt,sen=k,version=trans,r=r,p=pr,mejora=gg))
 write(pd.DataFrame(outp),'escala')
 print(pd.DataFrame(outp).round(3).to_string(index=False))
def others():
 x=pd.read_csv(d/'otros_donantes.csv')
 rows=[];rng=np.random.default_rng(20261212)
 for name in ['vol_ERC','area_MTG']:
  r=stats.rankdata(x[name]);n=sum(x.sin_demencia);n0=len(r)-n
  def auc(y):return (y-n*(n+1)/2)/(n*n0)
  v=auc(r[x.sin_demencia==1].sum())
  null=auc(np.asarray([sum(y) for y in itertools.combinations(r,n)]))
  p=np.mean(abs(null-.5)>=abs(v-.5)-1e-10)
  rows.append(dict(senal=name,prueba='AUC',n=len(x),estimacion=v,p=p))
  t=x.dropna(subset=['memoria_cruda'])
  a0=stats.rankdata(t[name]);a0-=a0.mean();b0=stats.rankdata(t.memoria_cruda);b0-=b0.mean()
  den=np.linalg.norm(a0)*np.linalg.norm(b0)
  rho=a0@b0/den
  nul=rng.permuted(np.broadcast_to(a0,(49999,len(a0))),axis=1)@b0/den
  rows.append(dict(senal=name,prueba='rho_memoria',n=len(t),estimacion=rho,p=(1+sum(abs(nul)>=abs(rho)-1e-10))/50000))
 df=pd.DataFrame(rows);df['holm']=adjust(df.p)
 write(df,'otros');print(df.round(3).to_string(index=False))
if __name__=='__main__':controls();others()
