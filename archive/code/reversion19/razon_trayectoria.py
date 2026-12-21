from wingo_n import *
from razon_teorema import components,precision,box,minabs,statistic,contrast,interval,pooled,s_limit,s_box_strict
from ndu_curso import panel,PRIM,BENCH, PAIRS
EX=dict(PRKCE='Q02156',GRIA2='P42262-2',GRIA2_canon='P42262',HOMER1='Q86YM7',PDHA1='P08559',IDH2='P48735',DBT='P11182',PAFAH1B3='Q15102',TRAPPC3='O43617')
MORE=['VGF/SCG2','NRN1/SCG2','PRKCE/PDCD6','GRIA2/PDCD6','GRIA2_canon/PDCD6','DBT/PAFAH1B3','TRAPPC3/PAFAH1B3','PHACTR1/DDB1']
EX.update(PHACTR1='Q9C0D0',DDB1='Q16531')
def terms():
 a=panel()|EX
 return [(x,a[l],a[r],'principal' if x in PAIRS else 'referencia') for x,(l,r) in list(PAIRS.items())+[(x,x.split('/')) for x in MORE]]
def dataw():
 t=pd.read_parquet(C/'wingo_n.parquet')
 # Each complete entry has a compatible t test in both regressions using the N from Supplementary Data 5.
 t=t[(t.cohorte.eq('Banner')&t.n5.eq(104))|(t.cohorte.eq('BLSA')&t.n5.eq(39))].copy()
 t['df']=t.n5-np.where(t.modelo.eq(5),4,2)
 t['v'],t['c'],t['d']=components(t.b,t.se,t.df)
 for k,x in zip('vlo vhi clo chi dlo dhi'.split(),box(t.b.to_numpy(),t.se.to_numpy(),t.df.to_numpy())):t[k]=x
 t['r']=t.c/np.sqrt(t.v)
 assert np.allclose(t.r,t.b/np.sqrt(t.b**2+t.df*t.se**2))
 return t
def splits(t):
 out=[]
 for site in ['Banner','BLSA']:
  t0=t[t.cohorte.eq(site)&t.modelo.eq(2)].set_index('proteina').sort_index()
  t1=t[t.cohorte.eq(site)&t.modelo.eq(5)].set_index('proteina').sort_index()
  assert t0.index.equals(t1.index)
  a=t0[['ac','gen','cohorte','n5']].copy()
  for k in ['v','c','d','r','p','q','se','b','clo','chi']:
   for j,w in enumerate([t0,t1]):a[k+str(j)]=w[k]
  for_table=lambda t:tuple(t[k].to_numpy() for k in 'vlo vhi clo chi dlo dhi'.split())
  a['s_cota']=s_limit(*[a[v].to_numpy() for v in ['v0','c0','v1','c1']])
  a['s_segura']=s_box_strict(for_table(t0),for_table(t1))
  assert np.all(a.s_segura+1.e-7>=a.s_cota)
  s=a.s_segura.min()
  a['s_global']=s
  a['min_lesion']=a.clo0-s*np.maximum(a.chi1,0.)
  a['max_lesion']=a.chi0-s*np.minimum(a.clo1,0.)
  a['opuesta']=((a.min_lesion>0)&(a.chi1<0))|((a.max_lesion<0)&(a.clo1>0))
  a['direccion_segura']=np.where(a.min_lesion>0,1,np.where(a.max_lesion<0,-1,0))
  a['min_frac_lesion_X']=np.maximum(0.,1-s*t1.vhi/t0.vlo)
  a['max_cor_sin_lesion']=np.sqrt(s)*np.maximum(abs(t1.clo),abs(t1.chi))/np.sqrt(t0.vlo)
  a['min_abs_cor_lesion']=minabs(a.min_lesion,a.max_lesion)/np.sqrt(t0.vhi)
  out.append(a.reset_index())
  print(site,len(a),'s',s,'opuestas',int(a.opuesta.sum()))
  print(report(a.nsmallest(3,'s_segura'),'gen ac s_segura s_cota r0 r1 p1',6))
 return pd.concat(out,ignore_index=True)
def compare(t):
 out=[];detail=[]
 for test,x,y,group in terms():
  for model in [5,2]:
   row=dict(prueba=test,ac1=x,ac2=y,modelo=model,grupo=group)
   summary=[]
   for site in ['Banner','BLSA']:
    f=t[t.cohorte.eq(site)&(t.modelo==model)&t.ac_unica].set_index('ac')
    if x not in f.index or y not in f.index:continue
    a,b=f.loc[x],f.loc[y];df=a.df;assert df==b.df
    g=contrast(a.c,a.d,b.c,b.d,df)
    low=interval(a.clo,a.chi,a.dhi,b.clo,b.chi,b.dhi)
    assert abs(g)>=abs(low)-1.e-10 and low*g>=0
    rho=[]
    for rr in [-1.,-.5,0.,.25,.5,.75,.9,.95,1.]:
     z=contrast(a.c,a.d,b.c,b.d,df,rr)
     assert abs(z)+1.e-10>=abs(g)
     detail.append(dict(prueba=test,ac1=x,ac2=y,modelo=model,grupo=group,cohorte=site,df=df,cos=rr,t=z,r=z/np.sqrt(z*z+df),p=2*stats.t.sf(abs(z),df)))
    rmin=(a.d*a.d+b.d*b.d-((a.c-b.c)/stats.t.ppf(.975,df))**2)/(2*a.d*b.d)
    row|={site+'_'+k:v for k,v in dict(n=a.n5,df=df,c_x=a.c,c_y=b.c,r_x=a.r,r_y=b.r,t=g,t_seg=low,r_seg=low/np.sqrt(low**2+df),p_seg=2*stats.t.sf(abs(low),df),cos_necesario=rmin).items()}
    summary.extend([low,df])
   row['valida']=len(summary)==4
   row['p_max'],row['p_z']=[float(v) for v in pooled(*summary)] if row['valida'] else [1.,1.]
   out.append(row)
 a=pd.DataFrame(out)
 for _,z in a.groupby(['grupo','modelo']):
  for key in ['p_max','p_z']:a.loc[z.index,'holm_'+key]=holm(z[key])
 save(a,'razon_curso')
 save(detail,'razon_coseno')
 print(report(a.query('modelo==5'),'prueba valida Banner_r_seg BLSA_r_seg p_max p_z holm_p_z',5))
def main():
 t=dataw();a=splits(t);save(a,'razon_partes');compare(t)
if __name__=='__main__':main()
