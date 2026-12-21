from razon_composicion import *
from razon_teorema import *
def main():
 t=dataw();out=[];m='Q5R3B4';s='A0A087WVZ0'
 common=[x for x in REFS['Mito'] if t[t.ac.eq(x)&t.ac_unica].shape[0]==4]
 for site in ['Banner','BLSA']:
  for model in [5,2]:
   f=t[(t.cohorte==site)&(t.modelo==model)&t.ac_unica].set_index('ac')
   for other in [[s],common]+[[i] for i in common]:
    row=dict(cohorte=site,modelo=model,contraste='MPC2-MPC1' if other==[s] else 'MPC2-MITO' if len(other)>1 else 'MPC2-'+f.loc[other[0],'gen'],ref=','.join(other))
    if m not in f.index or not set(other).issubset(f.index):
     out.append(row|dict(aplicable=False));continue
    u=f.loc[[m]+other];df=u.df.iloc[0];assert u.df.nunique()==1
    w=np.array([1.]+[-1./len(other)]*len(other))
    v=statistic(u.c.to_numpy(),u.d.to_numpy(),df,w)
    lo=u.clo.iloc[0]-u.chi.iloc[1:].mean();hi=u.chi.iloc[0]-u.clo.iloc[1:].mean()
    bound=(max(lo,0.)+min(hi,0.))/(u.dhi@abs(w))
    assert abs(bound)<abs(v[0])+1.e-10
    out.append(row|dict(aplicable=True,n=u.n5.iloc[0],df=df,t_min=v[0],r_min=v[2],p_max=v[3],cota_t=bound,cota_r=bound/np.sqrt(bound**2+df),cota_p=2*stats.t.sf(abs(bound),df),signo_estable=bound!=0))
 z=pd.DataFrame(out)
 save(z,'mpc_cota')
 print(report(z[z.contraste.isin(['MPC2-MITO','MPC2-MPC1'])],'cohorte modelo contraste aplicable n cota_r cota_p'))
 v=pd.read_parquet(C/'larga_intervalos.parquet')
 v=v.loc[v.gen.isin(['MPC1','MPC2'])]
 save(v,'mpc_s10')
if __name__=='__main__':main()
