from datos import *
spec={'base':[],'neu':['N'],'vol':['V'],'juntos':['N','V']}
def primary():
 rng=np.random.default_rng(20261212)
 tt=pop.copy();C=des(tt,full)
 rows=[];pred=tt[['id','casi','memoria']].copy()
 M={k:matrix(tt,full+v) for k,v in spec.items()};H=M['base']
 repeat=[]
 for it in range(50):
  sets=np.array_split(rng.permutation(len(tt)),5)
  rep={k:matrix(tt,full+v,sets) for k,v in spec.items()}
  for tgt in ['casi','memoria']:
   y=tt[tgt].to_numpy()
   for k in ['neu','vol','juntos']:
    repeat.append(dict(division=it+1,variable=tgt,modelo=k,mejora=gain(y,rep['base'],rep[k])))
 rep=pd.DataFrame(repeat);write(rep,'pliegues')
 for tgt in ['casi','memoria']:
  y=tt[tgt].to_numpy()
  for k,F in M.items():
   pred[tgt+'_'+k]=F@y
   if k=='base':continue
   p=pperm(y,C,H,F,rng)
   err=y-F@y;err0=y-H@y
   rs=rep[(rep.variable==tgt)&(rep.modelo==k)].mejora
   rows.append(dict(variable=tgt,modelo=k,ganancia=gain(y,H,F),p_perm=p,mejor=np.sum(abs(err)<abs(err0)),rmse0=np.mean(err0**2)**.5,rmse=np.mean(err**2)**.5,mae0=np.abs(err0).mean(),mae=np.abs(err).mean(),n_positivo=(rs>0).sum(),mediana=rs.median(),pliegue05=rs.quantile(.05),pliegue95=rs.quantile(.95)))
 res=pd.DataFrame(rows);res['holm']=adjust(res.p_perm)
 print(res.round(4).to_string(index=False),flush=True)
 write(res,'principal');write(pred,'predicciones')
def direct():
 ec['dens_calc']=ec.millones/ec.volumen
 assert len(ec)==20 and len(ec[ec.cdr==0])==10
 rows=[]
 for group,df in [('todos',ec),('con_sintomas',ec[ec.cdr>0])]:
  for k in ['millones','volumen','densidad_tabla','dens_calc']:
   r=stats.spearmanr(df[k],df.cdr).statistic
   x0=df.copy();x0['f']=(x0.sexo=='F').astype(int)
   rc=partial(stats.rankdata(df.cdr),stats.rankdata(df[k]),des(x0,['edad','f']))[0]
   rows.append(dict(grupo=group,n=len(df),metrica=k,rho=r,rho_edad_sexo=rc))
 l=pd.DataFrame(rows);print(l.round(3).to_string(index=False))
 write(l,'recuento_externo')
 z=ec.groupby('cdr')[['millones','volumen','densidad_tabla']].mean()
 print(z.round(3).to_string())
 write(z.reset_index(),'por_cdr')
if __name__=='__main__':direct();primary()
