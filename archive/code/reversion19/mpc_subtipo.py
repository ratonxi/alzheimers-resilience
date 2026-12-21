from seattle_balance import PRIMARY
from mpc_clase import *
def subcount(stem):
 genes=['MPC1','MPC2','ATP8A1','MYH10','SARM1','DBT','GRHPR','NDUFS8','PRKCG','S100B','PAFAH1B3','PDHA1']
 a,b=ext(stem,genes)
 for reg in ['ITG','STG','V1C','MTG','DFC']:
  v=a[(a['Brain Region']==reg)&(a.method==NREG[reg])&~a.experiment_component_failed].copy()
  q=v.groupby(['id','Supertype'])[['n','suma_X']].sum()
  ct=b.loc[v.index].groupby([v.id,v.Supertype]).sum()
  denom=q.groupby(level=0).sum()
  keep=denom[denom.n.ge(50)].index
  v=v[v.id.isin(keep)]
  for label,(dn,x,cpm) in comb(v,b)[0].items():
   yield reg,label,'panel',dn,x,cpm
  for s in v.Supertype.unique():
   u=q.xs(s,level='Supertype')
   for threshold in [5,15,30]:
    t=u[u.n.ge(threshold)&u.index.isin(keep)]
    if len(t)<16:continue
    nums=ct.xs(s,level='Supertype').loc[t.index]
    yield reg,'umbral_'+str(threshold),s,t,nums,nums.div(t.suma_X,axis=0)*1.e6
  til=denom.loc[keep].copy()
  total=ct.groupby(level=0).sum().loc[keep]
  for s in v.Supertype.unique():
   q1=til-q.xs(s,level='Supertype').reindex(keep,fill_value=0)
   q1=q1[q1.n.ge(30)]
   if len(q1)<16:continue
   nums=(total-ct.xs(s,level='Supertype').reindex(keep,fill_value=0)).loc[q1.index]
   yield reg,'excluye',s,q1,nums,nums.div(q1.suma_X,axis=0)*1.e6
def main():
 rows=[]
 for stem in ['Lamp5','Vip','Pvalb','Sst']:
  print(stem,flush=True)
  for reg,how,s,d,x,cpm in subcount(stem):
   if reg!='ITG' and s!='panel':continue
   expr=np.log2(cpm+.5)
   for g in PRIMARY:
    a,b=g.split('/')
    expr[g]=expr[a]-expr[b]
   df=join0(expr)
   for name in ['placas','AT8','NeuN']:df[name]=df[name+'_'+reg]
   df['prof']=np.log(d.suma_X/d.n);df['ln']=np.log(d.n)
   for tag,cc in [('base',C0),('densidad',C1)]:
    basic=massfit(df,list(expr),'AT8',cc,True,True)
    if basic.empty:continue
    z=x.loc[df.dropna(subset=['AT8']+cc).index]
    basic['mediana_min']=[min(z[k].median() for k in name.split('/')) for name in basic.senal]
    basic['ceros']=[z[k.split('/')].eq(0).any(axis=1).sum() for k in basic.senal]
    basic['p_cobertura']=np.where(basic.mediana_min>=5,basic.p,1)
    rows.append(basic.assign(clase=stem,region=reg,metodo=how,subtipo=s,ajuste=tag))
 t=pd.concat(rows,ignore_index=True)
 t['holm']=holm(t.p_cobertura);t['q']=bh(t.p_cobertura)
 save(t,'mpc_subtipo')
 f=t.query("senal=='MPC2' and region=='ITG' and clase=='Lamp5' and ajuste=='base'")
 print(report(f,'metodo subtipo n mediana_min r p p_cobertura q',5))
 print(report(t.nsmallest(5,'p_cobertura'),'clase region ajuste metodo subtipo senal n r p q',6))
if __name__=='__main__':main()
