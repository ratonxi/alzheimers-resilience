from modelos import *
def matched():
 p=tabla('parejas');ids=dict(zip(a.id,a.index))
 ix=np.arange(len(a));sets=[];res=[]
 for r in p.itertuples():
  v=np.array([ids[r.id_a],ids[r.id_b]]);sets.append(v)
  t=np.setdiff1d(ix,v)
  for k in cols:
   X=trainx(x,cols[k],t)
   B=ridge(X,t)
   acc=X[v]@B
   if k=='arn':acc+=mol(t,v,B)[0]
   pred=acc@a.casi.to_numpy()[t]
   res.append(dict(par=r.par,modelo=k,diferencia_real=r.distancia_casi,diferencia_estimada=pred[0]-pred[1],acierto=int(pred[0]>pred[1])))
 z=pd.DataFrame(res)
 write(z,'fuera_pareja')
 print('orden predicho',z.groupby('modelo').acierto.sum().to_dict())
 keys=['late','lewy','microinfartos','arteriolas','caa','media_tau','media_ab','neun','iba','gfap']
 s=[]
 for k in keys:
  u=p[k+'_a']-p[k+'_b'];lo=(u<0).sum();hi=(u>0).sum()
  s.append(dict(medida=k,menor=lo,igual=(u==0).sum(),mayor=hi,p_signos=stats.binomtest(lo,lo+hi).pvalue if lo+hi else 1))
 sd=pd.DataFrame(s);sd['holm']=adjust(sd.p_signos);write(sd,'signos_parejas')
 print('signos',sd.round(3).to_string(index=False))
def check():
 raw=pd.read_csv(data/'visitas.csv')
 sl=raw.dropna().groupby('id').apply(lambda d:stats.linregress(d.anos,d.memoria_visita).slope)
 c=x.copy();c['n_visitas']=a.visitas;c['memoria_cruda']=sl.reindex(a.id).to_numpy()
 assert np.isfinite(c.memoria_cruda).all()
 print('relación memoria observada',c.memoria_cruda.corr(c.memoria))
 c['late2']=(a.late>=2).astype(int)
 v=np.arange(len(c))
 s=[]
 for nam,ix,reg,other in [('todos',v,.1,[]),('intermedia_alta',v[a.adnc>=2],.1,[]),('alta',v[a.adnc==3],.1,[]),('seguimiento',v,.1,['seguimiento','n_visitas']),('al_menos_5_anos',v[a.anos_visitas>=5],.1,[]),('ajuste_APOE',v,.1,['APOE4']),('penal_mayor',v,.5,[]),('penal_menor',v,.025,[]),('sin_late3',v[a.late<3],.1,[])]:
  df=c.loc[ix].reset_index(drop=True);n=len(df);si=np.arange(n)
  def make(keys):
   P=np.zeros((n,n))
   for j in si:
    t=si[si!=j];X=trainx(df,keys+other,t);B=ridge(X,t,reg)
    P[j,t]=X[j]@B
   return P
  P=make(m1);O=make(m2);L=make(m1+['late']);L2=make(m1+['late2'])
  for tgt in ['casi','memoria','memoria_cruda']:
   y=df[tgt].to_numpy()
   s.append(dict(version=nam,n=n,resultado=tgt,otras=effect(y,P,O),late=effect(y,P,L),late_bin=effect(y,P,L2),r_late=partial(y,df.late,design(df,m1+other))[0]))
 df=pd.DataFrame(s);write(df,'sensibilidad')
 print(df[(df.resultado=='casi')|(df.version=='todos')].round(3).to_string(index=False))
 # True delete-one refits, including validation on the other n-1 individuals.
 rows=[]
 for t in ['casi','memoria']:
  y=c[t].to_numpy()
  losses=[]
  for k in [m1,m2,m1+['late']]:
   err=np.zeros((len(a),len(a)))
   for i in v:
    for j in v[v>i]:
     keep=v[(v!=i)&(v!=j)];X=trainx(c,k,keep)
     pr=X[[i,j]]@ridge(X,keep)@y[keep]
     err[i,j]=(pr[1]-y[j])**2;err[j,i]=(pr[0]-y[i])**2
   losses.append(err.sum(1))
  for i in v:rows.append(dict(resultado=t,excluido=a.id[i],otras=1-losses[1][i]/losses[0][i],late=1-losses[2][i]/losses[0][i]))
 outc=pd.DataFrame(rows);write(outc,'reajuste_sin_una_persona')
 print(outc.groupby('resultado')[['otras','late']].agg(['min','max']).round(4).to_string())
if __name__=='__main__':matched();check()
