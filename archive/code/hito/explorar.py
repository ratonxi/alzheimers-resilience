from modelos import *
def co():
 dic={('fuera_'+t):[k for k in m2 if k!=t] for t in cop}
 for k in cop:dic['solo_'+k]=m1+[k]
 dic.update(areas=m1,otras=m2)
 H,_=maps(loo(),genes=False,custom=dic)
 rng=np.random.default_rng(30261212)
 rows=[]
 for t in ['casi','memoria']:
  y=a[t].to_numpy()
  for k in cop:
   v='fuera_'+k;f='solo_'+k
   r,p=partial(y,x[k],design(x,dic[v]))
   r0,p0=partial(y,x[k],design(x,m1))
   d=effect(y,H[v],H['otras'])
   d1=effect(y,H['areas'],H[f])
   pv,_=permtest(y,m1,H['areas'],H[f],rng)
   rt=[]
   for i in a.index:
    ix=a.index!=i
    rt.append(partial(y[ix],x.loc[ix,k],design(x[ix],dic[v]))[0])
   rows.append(dict(resultado=t,variable=k,r_parcial=r,p=p,r_base=r0,p_base=p0,aporte_final=d,aporte_solo=d1,p_solo=pv,r_min=min(rt),r_max=max(rt)))
 d=pd.DataFrame(rows)
 for s in ['p','p_base','p_solo']:d['holm_'+s]=adjust(d[s])
 print(d.round(4).to_string(index=False))
 write(d,'otras_lesiones')
def genes():
 ix=np.arange(len(a));b=tabla('pesos_fijos')
 sel=np.isin(e['genes'],b.gen)
 assert np.array_equal(e['genes'][sel],b.gen)
 c=design(x,m4)
 r,p=partial(a.casi,glogs[:,sel],c)
 b['r_global']=r;b['p']=p;b['q']=adjust(p,'fdr_bh')
 r,p=partial(a.memoria,glogs[:,sel],c)
 b['r_mem']=r;b['p_mem']=p;b['q_mem']=adjust(p,'fdr_bh')
 print('Genes q <.05',sum(b.q<.05),sum(b.q_mem<.05),'min q',b.q.min(),b.q_mem.min())
 write(b.sort_values('p'),'genes')
 t=a.casi.to_numpy()
 features=cop+histo+['tdp','sinucleina','nucleos','neu_area','APOE4']
 u=[]
 for g in features:
  cc=design(x,m2 if g not in cop else [l for l in m2 if l!=g])
  for var in ['casi','memoria']:
   r,p=partial(a[var],x[g],cc)
   u.append(dict(variable=g,resultado=var,r=r,p=p))
 df=pd.DataFrame(u);df['q']=adjust(df.p,'fdr_bh')
 print(df.nsmallest(5,'p').round(3).to_string(index=False));write(df,'medidas_exploratorias')
if __name__=='__main__':co();genes()
