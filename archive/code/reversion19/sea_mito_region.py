from sea_mito import *
FOCUS='fija fija_nuc total total_nuc cadena atp nuc_I_IV ADN_mt cinco once gen_ATP8A1 gen_VGF gen_NRN1 NDUFS8_GRHPR VGF_SCG2'.split()
VARS0='AT8 nAT8 NeuN prof placas balance ln logtotal'.split()
def get_t():
 t={}
 for k in E4+I4:
  for a,b,q,x in grouped(*readraw(k)):
   if b!=HT:continue
   v,_=panel_index(x,q)
   t[k,a]=(q[VARS0],v[FOCUS])
 return t
def matching(t,stems,other):
 out=[]
 for k in stems:
  u,v=t[k,'ITG'];w,z=t[k,other]
  both=u.index.intersection(w.index)
  out.append([u.loc[both],v.loc[both],w.loc[both],z.loc[both]])
 a,x=aggregate([i[:2] for i in out],3)
 b,y=aggregate([i[2:] for i in out],3)
 assert a.index.equals(b.index) and a.nclasses.equals(b.nclasses)
 assert (a.ln>0).all() and (b.ln>0).all()
 d=join0(pd.concat([a.add_prefix('a_'),b.add_prefix('b_'),x.add_prefix('l_'),y.add_prefix('r_')],axis=1))
 return d
def per(d,group,other):
 d=d.copy();carr=[];res=[]
 for u in ['AT8','nAT8','NeuN','placas','prof','ln','balance']:
  d['m_'+u]=(d['a_'+u]+d['b_'+u])/2
  d['d_'+u]=d['a_'+u]-d['b_'+u]
 for u in FOCUS:
  d['m_'+u]=(d['l_'+u]+d['r_'+u])/2
  d['d_'+u]=d['l_'+u]-d['r_'+u]
 for u in ['AT8','nAT8','NeuN','placas','prof','ln','balance']+FOCUS:
  f,g=['l_','r_'] if u in FOCUS else ['a_','b_']
  q=d[[f+u,g+u,'m_'+u,'d_'+u]].dropna()
  if len(q)<12:continue
  j,k,m,z=q.values.T
  carr.append(dict(clase=group,control=other,senal=u,n=len(q),tres=int(d.loc[q.index].a_nclasses.eq(3).sum()),sdITG=j.std(ddof=1),
   sdOtro=k.std(ddof=1),sdMedia=m.std(ddof=1),sdDif=z.std(ddof=1),r=np.corrcoef(j,k)[0,1],rs=stats.spearmanr(j,k).statistic))
 sets={'persona':['edad','mujer'],'ambos':['a_placas','b_placas','a_prof','b_prof'],'diferencia':['d_placas','d_prof'],
  'media':['m_placas','m_prof'],'calidad':['a_balance','b_balance','a_ln','b_ln'],'neuronas':['a_NeuN','b_NeuN'],'anat':['derecho','rel_itg']}
 adj=sets['persona']+sets['ambos']
 for tau in ['AT8','nAT8']:
  at='a_'+tau;other_at='b_'+tau
  tasks=[('local',at,adj),('otro_at',at,adj+[other_at]),('entre','m_'+tau,sets['persona']+sets['media']),
         ('dentro','d_'+tau,sets['diferencia']),('dentro_media','d_'+tau,sets['diferencia']+['m_'+tau,'m_placas','m_prof'])]
  for nm in ['calidad','neuronas','anat']:tasks.append((nm,at,adj+sets[nm]))
  for nm,pred,cc in tasks:
   cols=[a+'_'+f for a in ['l','r','m','d'] for f in FOCUS]
   sel=d.dropna(subset=[pred]+cc)
   fit=massfit(sel,cols,pred,cc,invert=True)
   if fit.empty:continue
   fit[['lado','senal']]=fit.senal.str.split('_',n=1,expand=True)
   piv=fit.pivot(index='senal',columns='lado',values='b').dropna()
   assert np.allclose(piv.l-piv.r,piv.d,atol=1.e-9)
   assert np.allclose((piv.l+piv.r)/2,piv.m,atol=1.e-9)
   res.append(fit.assign(clase=group,control=other,rasgo=tau,modelo=nm))
 return pd.concat(res,ignore_index=True),pd.DataFrame(carr)
def run():
 t=get_t();tabs=[];desc=[]
 for k in ['E4','I4']:
  for j in ['STG','V1C']:
   d=matching(t,PAIRS[k],j)
   one,two=per(d,k,j)
   tabs.append(one);desc.append(two)
 u=pd.concat(tabs,ignore_index=True)
 v=pd.concat(desc,ignore_index=True)
 a=u.rasgo.eq('AT8')&u.modelo.eq('local')&u.senal.eq('fija')
 b=a&u.lado.eq('d')
 assert b.sum()==4
 u.loc[b,'holm4']=holm(u.loc[b,'p'])
 u['q']=bh(u.p)
 save(u,'sea_mito_regional')
 save(v,'sea_mito_acuerdo')
 print(report(u[a],'clase control lado n b r p r_rangos p_rangos holm4',4))
 print(report(u.nsmallest(3,'p'),'clase control modelo rasgo lado senal n r p q',7))
if __name__=='__main__':run()
