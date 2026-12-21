from tres_datos import *
def robust(t,x,y,adj=CLIN_N):
 z=t[[x,y]+adj].dropna();a=z[x].to_numpy();b=z[y].to_numpy()
 H=matrix(z,adj);M=np.eye(len(z))-H@np.linalg.pinv(H)
 px=M@a;py=M@b
 beta=(px@py)/(px@px);res=py-px*beta
 den=px@px
 weight=(px/den)**2*(res/(M.diagonal()-px**2/den))**2
 return dict(var_mayor=weight.max()/weight.sum(),r_ordinal=stats.spearmanr(px,py).statistic,
  r_pesos=np.sum(px*py)/np.sqrt((px@px)*(py@py)),cuota_x=px.dot(px)/(np.var(a)*len(a)))
def main():
 h=[inputs(f) for f in ['ARN','ATAC','MERFISH']]
 z=pd.read_parquet(OLD/'merfish.parquet',columns=['id','layer','good','Subclass','Supertype','conf']).rename(columns={'Subclass':'sub','Supertype':'sup'})
 h.append(z.loc[z['sub'].isin(INH+EXC)].copy())
 data={s:abc(v)[0] for s,v in zip(['ARN','ATAC','MERFISH','Completa'],h)}
 rows=[];sample=[];sensitivity=[]
 c=clin().join(stain())
 for label in ['ARN','ATAC','MERFISH']:
  d=c.join(data[label],how='inner')
  t=d[d.S.ge(50)]
  for new in ['todos','sin_SA','rango','2pct','5pct','lineal','sqrt','recorte']:
   for x in ['porcion','BA','fA','fB','fV']:
    for y,adj in [('logD_gr',CLIN_N+['int_gr']),('int_gr',CLIN_N+['logD_gr']),('logD_gr',CLIN_N),('logD_delta',CLIN_N),('int_delta',CLIN_N),('AT8_MTG',CLIN_N),('NeuN_MTG',CLIN_N)]:
     a=t[[x,y]+adj].copy()
     if new=='rango':a=a.rank()
     if new=='sin_SA':a=a.loc[t.SA.eq(0)]
     if new in ['2pct','5pct']:
      k=int(new[0])*.01
      for b in [x,y]+adj:
       if a[b].nunique()>8:a[b]=a[b].clip(*a[b].quantile([k,1-k]))
     if new=='recorte':a=a.loc[a[x].between(*a[x].quantile([.05,.95]))]
     if new in ['lineal','sqrt']:
      if 'logD' not in y:continue
      if y=='logD_gr':a[y]=np.exp(a[y]*(.5 if new=='sqrt' else 1))
      else:continue
     if len(a)<len(adj)+9:continue
     u=regress(a,x,y,adj)
     v=robust(a,x,y,adj)
     assert np.isclose(u['r'],v['r_pesos'])
     sensitivity.append(dict(modalidad=label,senal=x,y=y,tipo=new,ajuste='intensidad' if 'int_gr' in adj else 'densidad' if 'logD_gr' in adj else 'no',**u,**v))
  for tag,b in [('todos',d),('50',t),('SA',t[t.SA.eq(1)]),('noSA',t[t.SA.eq(0)])]:
   if len(b)<5:continue
   for x in ['A','B','C','V','S','NeuN_MTG','int_gr','dens_gr','porcion','BA']:
    sample.append(dict(origen=label,muestra=tag,x=x,n=len(b),media=b[x].mean(),mediana=b[x].median(),p10=b[x].quantile(.10),p90=b[x].quantile(.90)))
 a=h[2]
 xyz=[]
 for layer in LAYERS:
  z=abc(a.loc[a.layer.eq(layer)])[0]
  r=z[['A','B','C','V','S','I','N']].sum(axis=0).to_dict()
  xyz.append(dict(capa=layer,**r))
 s=pd.DataFrame(xyz)
 for k in ['A','B','C','V']:s[k+'_pct']=100*s[k]/s[k].sum()
 save(s,'tres_capas');save(sample,'tres_serie')
 t=pd.DataFrame(sensitivity);t['q_global']=bh(t.p);save(t,'neu_robustez')
 for n,m in combinations(data,2):
  if n=='MERFISH' and m=='Completa':continue
  for cut in [0,50]:
   x,y=data[n],data[m]
   common=x.index[x.S.ge(cut)].intersection(y.index[y.S.ge(cut)])
   for key in ['nA','nB','nV','nS','porcion','BA','VC','fA','fB','fV','fS']:
    v=pd.DataFrame({'a':x.loc[common,key],'b':y.loc[common,key]}).dropna()
    a0=v.a.to_numpy();b0=v.b.to_numpy()
    r=stats.pearsonr(a0,b0);rho=stats.spearmanr(a0,b0)
    loo=[np.corrcoef(np.delete(a0,k),np.delete(b0,k))[1,0] for k in range(len(v))]
    rows.append(dict(x=n,y=m,corte=cut,medida=key,n=len(v),r=r.statistic,p=r.pvalue,rho=rho.statistic,p_rho=rho.pvalue,lo=min(loo),hi=max(loo)))
 u=pd.DataFrame(rows);save(u,'tres_modalidades')
 print(report(t[(t.modalidad=='ARN')&(t.senal=='porcion')&(t.y=='logD_gr')&(t.ajuste=='intensidad')],'tipo n r p var_mayor r_ordinal'))
 print(report(u[u.x.eq('ARN')&u.y.isin(['MERFISH','Completa'])&u.corte.eq(0)&u.medida.isin(['nV','nA','nB','BA','porcion'])],'y medida n r rho'))
 print(report(s,'capa A B C A_pct B_pct C_pct'))
if __name__=='__main__':main()
