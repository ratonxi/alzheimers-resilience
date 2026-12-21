from datos import *
def correction():
 base=core+other
 C=des(a,base);H=matrix(a,base)
 # Family of 8 regional indicators x two correlated cognitive outcomes.
 # Same row permutation for both outcomes. This local correction cannot cover previous selections.
 F={k:matrix(a,base+[k]) for k in qcols}
 rng=np.random.default_rng(907)
 n=len(a);perm=rng.permuted(np.broadcast_to(np.arange(n),(9999,n)),axis=1)
 ans=[];family=[]
 for tgt in ['casi','memoria']:
  y=a[tgt].to_numpy();rr=resid(C,y);Y=(y-rr)[:,None]+rr[perm].T
  kg={k:gain(y,H,J) for k,J in F.items()}
  g=np.asarray([gain(Y,H,J) for J in F.values()])
  family.append(g.max(0))
  ans.append(dict(resultado=tgt,seleccion=max(kg,key=kg.get),ganancia=max(kg.values()),p_ocho=(1+sum(g.max(0)>=max(kg.values())))/10000))
 f=np.max(np.stack(family),0)
 for r in ans:r['p_dieciseis']=(1+sum(f>=r['ganancia']))/10000
 t=pd.DataFrame(ans);print(t.round(4).to_string(index=False));write(t,'permutacion_regional')
 # Refit with each donor removed for DFC (exploratory)
 rows=[]
 for j in a.index:
  z=a.drop(index=j)
  q=gain(z.memoria.to_numpy(),matrix(z,base),matrix(z,base+['tau_DFC']))
  rows.append(dict(excluido=a.loc[j,'id'],ganancia=q))
 t=pd.DataFrame(rows);write(t,'retirar_uno')
 print('eliminar uno',t.ganancia.min(),t.ganancia.max())
if __name__=='__main__':correction()
