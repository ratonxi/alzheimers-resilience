from king_datos import *
from sea_test import prueba
from itertools import product
REGS=['BA2021','ambas','BA17']
OUTCOMES={'MHT':'infancia','pendiente':'inicial','mhtcambio':'mht70','gfinal':'inicial','mht79':'infancia','gintermedia':'inicial'}
VARS='logA logB D F K Ksat Karchivo P Pcalc Ks Kp asym fA fB grosor'.split()
def regional(q,a,mode='todas',zona='BA2021'):
 t=q[q.valida].copy() if mode=='todas' else q[q.compatible].copy()
 for key in ['operador','anti']:
  for j in [-1,0,1,2]:t[key+str(j)]=t[key].eq(j).astype(float)
 cols=[x for x in t.columns if x.startswith('operador') or x.startswith('anti')]
 get=t.groupby(['id','Region'])
 g=get[VARS].median().join(get[cols].mean()).join(get.size().rename('recuentos'))
 g['grosort']=g.xs('BA2021',level=1).grosor.reindex(g.index,level='id')
 if zona=='ambas':
  v=g.xs('BA2021',level=1)
  b=g.xs('BA17',level=1)
  mat=(v+b)/2
 elif zona=='diferencia':
  mat=g.xs('BA2021',level=1)-g.xs('BA17',level=1)
  mat['grosort']=g.xs('BA2021',level=1).grosor
 else:mat=g.xs(zona,level=1)
 return a.join(mat,how='inner')
def fit(d,x,y,adj,N=0):
 z=d[[x,y]+adj].dropna()
 if len(z)<len(adj)+6 or z.nunique().min()<=1:return
 u=np.c_[matrix(z,adj),st(z[x])]
 if np.linalg.matrix_rank(u)<u.shape[1]:return
 if np.max(np.diag(u@np.linalg.pinv(u)))>=1-1.e-6:return
 return prueba(z,x,y,adj,N)
def compare(t):
 out=[]
 for c in ['LBC','YC']:
  u=t[t.Cohort.isin([c,'AD'])]
  for x in VARS:
   v=fit(u,'AD',x,[])
   if v:
    r=dict(vs=c,y=x,n_AD=u.loc[u.Cohort.eq('AD'),x].count(),n_cmp=u.loc[u.Cohort.eq(c),x].count(),**v)
    if x not in ['fA','fB','grosor']:r.update(scale(v))
    out.append(r)
 return out
def main():
 t,a=human();q=atlog(t)
 group=[];h=[];qc=[];sens=[];corr=[]
 for mode,zona in product(['todas','compatibles'],REGS+['diferencia']):
  w=regional(q,a,mode,zona)
  info=dict(modo=mode,zona=zona)
  group.extend([{**info,**g} for g in compare(w)])
  d=w.loc[w.Cohort.eq('LBC')].copy()
  for c in ['K','P','F','D','Ksat','Karchivo','asym','logA','logB','grosort']:
   for b in ['K','F','P','Ksat','D']:
    z=d[[b,c]].dropna()
    if len(z)>=4:
     corr.append(dict(**info,x=b,y=c,n=len(z),r=z.corr().iloc[1,0],rho=z.corr(method='spearman').iloc[1,0]))
  for c0 in ['MHT','pendiente']:
   c=d[['K','P','sexo',c0,OUTCOMES[c0]]].dropna()
   v=fit(d,'K',c0,[OUTCOMES[c0],'sexo','P'],19999 if zona in REGS else 0)
   if v:h.append(dict(**info,y=c0,x='K',**v))
   qc.append(dict(**info,y=c0,n=len(c),mujeres=c.sexo.sum(),sd_y=c[c0].std(),sd_x=c.K.std(),r_KP=c.K.corr(c.P)))
  for y,k in OUTCOMES.items():
   for x in ['K','Ksat','Karchivo','F','P','logA','logB','D','asym','Ks','Kp']:
    models={'basico':[k,'sexo'],'P':[k,'sexo','P']}
    if x in ['K','Ksat','Karchivo','F','D']:
     models.update(dict(Braak=[k,'sexo','P','braakt'],calidad=[k,'sexo','P','operador0','anti0'],grosor=[k,'sexo','P','grosort'],con_A=[k,'sexo','logA'],con_B=[k,'sexo','logB'],oportunidad=[k,'sexo','D'],sinP=[k],simple=[]))
    for label,adj in models.items():
     if x in adj or (y not in ['MHT','pendiente'] and (x!='K' or label not in ['P','basico','simple'])):continue
     try:v=fit(d,x,y,adj)
     except (AssertionError,np.linalg.LinAlgError):continue
     if v:sens.append(dict(**info,y=y,x=x,modelo=label,**v))
 h=pd.DataFrame(h)
 primary=h[h.modo.eq('todas')&h.zona.isin(['BA2021','ambas'])].copy()
 assert len(primary)==4
 for key in ['p','p_perm']:
  primary[key+'_holm']=holm(primary[key])
  primary[key+'_holm6']=holm(np.r_[primary[key],1,1])[:4]
 save(primary,'king_principal');save(h,'king_estricto');save(group,'king_grupos');save(qc,'king_muestra');save(corr,'king_r')
 s=pd.DataFrame(sens);s['q']=bh(s.p);save(s,'king_sens')
 print(report(primary,'zona y n r p p_holm p_perm p_holm6 mejora mismo_signo'))
 print(report(h[h.modo.eq('compatibles')],'zona y n r p mejora mismo_signo'))
if __name__=='__main__':main()
