from syn_igual import *
from syn_dif import exact,diff
def data_all():
 t=metadata()
 f=t[t.lado.eq('pre')&t.grupo.ne('tecnico')&t.region.isin(['BA9','Hipp','DLCau'])]
 return pd.concat(pd.read_parquet(S/(d.md5+'.igual.parquet')) for d in f.itertuples(index=False)).merge(t,on='l')
def summarize(s,by):
 # Group means, sign tests and support of matching. Use only combinations with three or more independent individuals.
 groups=s.groupby(by)
 t=groups.agg(n=('coef','size'),media=('coef','mean'),mediana=('coef','median'),minimo=('coef','min'),maximo=('coef','max'),sd=('coef','std'),
  raw=('intensidad','mean'),soporte=('conserva','mean'),min_soporte=('conserva','min'),desbalance=('desbalance','mean'),max_desbalance=('desbalance','max'),med_cov=('n0ef','median'),min_eventos=('m1','min')).reset_index()
 t=t[t.n.ge(3)]
 f=s.assign(positivos=(s.coef>0)*1).groupby(by).positivos.sum().reset_index()
 t=t.merge(f,on=by)
 t['p_signos']=np.minimum(1,2*stats.binom.cdf(np.minimum(t.positivos,t.n-t.positivos),t.n,.5))
 t['se']=t.sd/np.sqrt(t.n)
 d=stats.t.ppf(.975,t.n-1)*t.se
 t['li']=t.media-d;t['ls']=t.media+d
 t['omite_min']=(t.n*t.media-t.maximo)/(t.n-1);t['omite_max']=(t.n*t.media-t.minimo)/(t.n-1)
 return t
def main():
 s=data_all();keys=['metodo','tau','corte','y']
 u=s[(s.tau=='pTau')|s.y.isin(['CD47menosSNAP','CD47','SNAP25','GATM'])]
 for name,ex in [('conjunto',[]),('series',['serie'])]:
  g=summarize(u,ex+['grupo','region']+keys)
  save(g,'syn_igual_'+name)
  if not ex:
   print(report(g.query("grupo=='PHAD' and region=='Hipp' and corte=='p98' and tau=='pTau' and y=='CD47menosSNAP'"),'metodo n media li ls positivos omite_min omite_max desbalance'))
   print(report(g.query("region=='Hipp' and corte=='p98' and metodo=='CD56' and y=='CD47menosSNAP'").sort_values(['grupo','media']),'grupo tau n media positivos'))
 t=exact(s,['region']+keys);save(t,'syn_igual_perm')
 a=exact(diff(s,keys),['ref']+keys);save(a,'syn_igual_perm_delta')
 print(report(t.nsmallest(3,'p_max'),'region metodo tau corte y delta p p_max m'))
 print(report(a.nsmallest(3,'p_max'),'ref metodo tau corte y delta p p_max m'))
if __name__=='__main__':main()
