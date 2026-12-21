from hurst_local import *
def lateral(d):
 a,b,h=pairs(d)
 rows=[];co=[];gates=[]
 for tag,t,u in [('BA37',a,b),('BA6',b,a)]:
  z=t.copy()
  for k in ['R_PRE','NRN1','PRE','R_AMPA','APPdentro','tau354','ab_rel','tau_rel','tau_cor']:
   z['otro_'+k]=u[k]
  for y in ['R_PRE','NRN1','R_AMPA','PRE']:
   for name,f in [('otra_area',['otro_'+y]),('local',['otro_'+y,'APPdentro','tau354']),
       ('ambas',['otro_'+y,'APPdentro','tau354','otro_APPdentro','otro_tau354']),
       ('segmentos',['otro_'+y,'ab_rel','tau_rel']),('nucleo',['otro_'+y,'ab_rel','tau_cor'])]:
    for r in fit_block(z,f,[y]):rows.append(dict(region=tag,modelo=name,**r))
  q=mix(t)
  for key in ['tau354','APPdentro','ab_rel','tau_rel','tau_cor']:
   # overlap is a descriptive sensitivity; use observed range within groups in this mixed-plex population
   v=q.groupby('libre')[key].agg(['min','max'])
   s=q[q[key].between(v['min'].max(),v['max'].min())]
   for r in fit_block(s,[key],['R_PRE']):gates.append(dict(region=tag,soporte=key,**r))
  for ab,ta in [('APPdentro','tau354'),('ab_rel','tau_rel')]:
   v=q.groupby('libre')[[ab,ta]].min().max()
   w=q.groupby('libre')[[ab,ta]].max().min()
   s=q[q[ab].between(v[ab],w[ab])&q[ta].between(v[ta],w[ta])]
   for r in fit_block(s,[ab,ta],['R_PRE']):gates.append(dict(region=tag,soporte=ab+'+'+ta,**r))
 for tag,t in [('BA37',a),('BA6',b),('BA37-BA6',h)]:
  z=mix(t)
  for y in ['R_PRE','NRN1','R_AMPA','PRE','N2N1']:
   for x,add in [('tau354','APPdentro'),('APPdentro','tau354'),('tau_rel','ab_rel'),('ab_rel','tau_rel'),('tau_cor','ab_rel'),('tau_neg','ab_rel')]:
    for how,zz,cc in [('todos',z,[]),('grupo',z,['libre']),('conjunto',z,['libre',add])]:
     if tag=='BA37-BA6' and how=='todos':continue
     for r in fit_block(zz,cc,[y],key=x):
      del r['n1'],r['n0']
      co.append(dict(region=tag,modelo=how,plano=x,**r))
 return pd.DataFrame(rows),pd.DataFrame(co),pd.DataFrame(gates)
def main():
 d,keys,aux=getlocal()
 a,b,c=lateral(d)
 for k,t in [('cruzada',a),('covaria',b),('soporte',c)]:save(t,'hurst_'+k)
 print(report(a[a.senal=='R_PRE'],'region modelo n cambio cambio_li cambio_ls r p',4))
 print(report(b.query("senal=='R_PRE' and modelo=='conjunto'"),'region plano n r b p',4))
 print(report(c[c.soporte.str.contains(r'\+')],'region soporte n cambio cambio_li cambio_ls r p',4))
if __name__=='__main__':main()
