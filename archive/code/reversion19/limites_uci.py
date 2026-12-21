from auditar_uci import *
def limites():
 q=proteinas();ix=grupos(q)
 d=patients();t=curves(d)[0]['T']
 x=summary(q)
 aa=np.log(x[:,0]);bb=np.log(x[:,1]);cc=np.log(x[:,8])
 v5=np.log(q[EV].to_numpy()).mean(axis=1)-np.log(q[IV].to_numpy()).mean(axis=1)
 scores={'balance':t.balance,'separado':t.separado,'i_log':t.i_log,'e_log':t.e_log}
 comb=[list(combinations(range(6),len(idx))) for idx in ix]
 desc=[];rows=[]
 for y,m,ym in [('balance',aa-bb,'masa'),('separado',aa-bb,'masa'),('balance',v5,'media5'),('separado',v5,'media5'),('balance',cc,'andamios'),('e_log',aa,'pE'),('i_log',bb,'pI')]:
  col=[scores[y].loc[t.Dx.eq(dx)].to_numpy() for dx in G]
  ms=[np.sort(m[i]) for i in ix]
  for g,(cp,mp) in enumerate(zip(col,ms)):
   desc.append(dict(lectura=y,proteina=ym,grupo=G[g],n_elec=len(cp),n_prot=len(mp),log_elec=cp.mean(),log_prot=mp.mean(),
                    geomelec=np.exp(cp.mean()),geomprot=np.exp(mp.mean())))
  for pair in [(0,2),(0,1),(1,2)]:
   i,j=pair;mc=ms[j].mean()-ms[i].mean();a=[];b=[];ee=[];ul=[];uh=[];ws=[];ts=[]
   def sz(z):return np.var(z,ddof=1)/len(z)
   def dr(z1,z2):
    v1=sz(z1);v2=sz(z2);se=np.sqrt(v1+v2)
    dof=(v1+v2)**2/(v1**2/(len(z1)-1)+v2**2/(len(z2)-1))
    return se,dof
   for low,high in product(comb[i],comb[j]):
    lc=np.sort(col[i][list(low)]);hc=np.sort(col[j][list(high)])
    d=hc.mean()-lc.mean()-mc
    assert np.isclose(d,(hc-ms[j]).mean()-(lc-ms[i]).mean())
    a.append(d)
    smin=dr(lc-ms[i],hc-ms[j])[0]
    smax=dr(lc-ms[i][::-1],hc-ms[j][::-1])[0]
    assert smin<=smax+1.e-10
    # t_minimum_df is conservative over all unknown within-group pairings.
    k=min(len(lc),len(hc))-1;de=stats.t.ppf(.975,k)*smax
    ul.append(d-de);uh.append(d+de)
    b.append(smin);ee.append(smax)
    ws.append(2*stats.t.sf(abs(d)/smax,k))
    ts.append(abs(d)/smax)
   dif=col[j].mean()-col[i].mean()
   rows.append(dict(lectura=y,proteina=ym,contraste=G[i]+'-'+G[j],subconjuntos=len(a),emparejamientos=len(a)*math.factorial(len(ms[i]))*math.factorial(len(ms[j])),
       f_todos=np.exp(dif),f_proteina=np.exp(mc),f_todos_div=np.exp(dif-mc),
       f_min=np.exp(min(a)),f_max=np.exp(max(a)),se_min=min(b),se_max=max(ee),envolvente_li=np.exp(min(ul)),envolvente_ls=np.exp(max(uh)),p_peor=max(ws),t_min=min(ts)))
 save(desc,'uci_grupos')
 save(rows,'uci_limites')
 u=pd.DataFrame(rows)
 print(report(u[u.contraste=='CTRL-AD'],'lectura proteina f_todos f_proteina f_min f_max envolvente_li envolvente_ls p_peor'))
if __name__=='__main__':limites()
