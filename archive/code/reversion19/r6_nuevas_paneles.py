from r6_rexach_qc import *
def controls(code,genes,level='principal',B=9999):
 pairs=tab('r6_pan_vecinos').query('modelo==@level')
 t=terms();pos={}
 for a in pairs.itertuples():
  options=[g for g in a.cercanos.split('|') if g in genes]
  if a.gen in genes and len(options)>=10:pos[a.gen]=options
 t=t[t.gen.isin(pos)].copy()
 g=pd.Index(sorted(pos))
 choices=np.empty((B+1,len(g)),int);choices[0]=genes.get_indexer(g)
 count=np.array([len(pos[j])for j in g])
 choices[1:]=-1
 rng=np.random.default_rng(591205)
 for j in np.argsort(count):
  cand=genes.get_indexer(pos[g[j]])
  ord1=np.argsort(rng.random((B,len(cand))),axis=1)
  a=cand[ord1[:,0]]
  bad=(choices[1:]==a[:,None]).any(axis=1)
  k=0
  while bad.any():
   k+=1
   assert k<len(cand)
   a[bad]=cand[ord1[bad,k]]
   bad=(choices[1:]==a[:,None]).any(axis=1)
  choices[1:,j]=a
 assert np.diff(np.sort(choices,axis=1),axis=1).min()>0 and choices.min()>=0
 rows=choices[:,g.get_indexer(t.gen)]
 assert np.array_equal(genes[rows[0]].to_numpy(),t.gen)
 return t,rows,len(g),int(count.min())
def score(z,t,rows):
 n=len(next(iter(z.values())))
 total=np.zeros((n,len(rows)))
 for c in W:
  u=t.clase.eq(c).to_numpy()
  if not u.any():continue
  si=np.sign(t.z.to_numpy()[u])
  raw=sum(w*z[j].to_numpy() for j,w in W[c].items())
  for i in range(0,len(rows),512):
   sl=slice(i,i+512)
   total[:,sl]+=raw[:,rows[sl][:,u]]@si
 total/=len(t)
 exp=signals(z,{j:r.median()for j,r in z.items()},t)[0]['todos'][0].to_numpy()
 assert np.allclose(total[:,0],exp)
 return total
def coeffs(v,cc,y):
 C=matrix(v,cc);H=np.eye(len(C))-C@np.linalg.pinv(C)
 x=H@v.x.to_numpy();r=H@y
 b=x@r/(x@x);rho=x@r/(np.linalg.norm(x)*np.linalg.norm(r,axis=0))
 return b,rho
def complete(k,q,x,mode,region,grp,ref,level,t,rr,ng,nmin,cut):
 a=k=='297004';how=[0,1,9]
 parts=[]
 for area in region.split('-'):
  d,z,low=rowset(q,x,how,area,mode,cut,[grp,ref])
  if min(d.dx.value_counts())<2 or d.dx.nunique()<2:return []
  sc=score(z,t,rr)
  parts.append((d,pd.DataFrame(sc,index=d.index)))
 d,s=parts[0]
 if len(parts)>1:
  u,y=parts[1];ix=d.index.intersection(u.index)
  d=d.loc[ix].copy();d['dep']-=u.loc[ix,'dep'];s=s.loc[ix]-y.loc[ix]
 if len(d)<6 or min(d.dx.value_counts())<2 or d.dx.nunique()<2:return []
 rows=[]
 for target in ['dx','tau'] if a else ['dx']:
  if a:v,cc=design(d,how,target)
  else:
   v=d.assign(x=d.dx.eq(grp).astype(float),dep_r=d.dep.rank());cc=['dep_r']
  raw=s.loc[v.index].to_numpy()
  for adj in [True,False]:
   controls=cc if adj else []
   key=dict(serie=k,area=region,modo=mode,grupo=grp,referencia=ref,variable=target,ajusta=int(adj),vecindario=level,genes=ng,contrastes=len(t),min_opciones=nmin,
            principal=(target=='dx' and adj and level=='principal'and ((a and mode=='autor')or (region,grp,ref)==comparisons.get(k))))
   b,r=coeffs(v,controls,raw)
   y=raw[:,0]-raw[:,1:].mean(axis=1);w=v.assign(signal=y)
   h=regress(w,'x','signal',controls)
   assert np.isclose(h['b'],b[0]-b[1:].mean())
   o={}
   for label,x0 in [('b',b),('r',r)]:
    o.update({label+'_real':x0[0],label+'_media':x0[1:].mean(),label+'_mediana':np.median(x0[1:]),label+'_inf':np.quantile(x0[1:],.025),label+'_sup':np.quantile(x0[1:],.975),label+'_cola':np.mean(x0>=x0[0]-1.e-12)})
   rows.append(dict(**key,**h,**o))
 return rows
def run():
 rows=[]
 for k in ['297004',*comparisons]:
  q,x=load(k,allg=True)
  modes=['autor','alternativa','modelo'] if k=='297004'else ['modelo']
  regions=[('MTG','AD','control')] if k=='297004'else [comparisons[k]]
  if k=='Rexach':regions+=[(v,r,'control')for v in ['INS','M1','INS-M1']for r in ['AD','Pick','PSP'] if (v,r)!=('INS','AD')]
  elif k=='222494':regions+=[('frontal','familiar','control')]
  for lev in ['principal','estricto','relajado']:
   t,rr,ng,nmin=controls(k,x.columns,lev)
   for mode in modes:
    if lev!='principal'and mode in ['alternativa','modelo'] and k=='297004':continue
    for area,grp,ref in regions:
     if lev!='principal'and k=='Rexach'and area!='INS':continue
     rows+=complete(k,q,x,mode,area,grp,ref,lev,t,rr,ng,nmin,10 if k=='297004' else 5)
   print(k,lev,ng,len(t),len(rows),flush=True)
 a=pd.DataFrame(rows);assert a.principal.sum()==5
 a.loc[a.principal,'holm5']=holm(a.loc[a.principal,'p']);a['q']=bh(a.p)
 save(a,'r6_nuevas_paneles')
 print(report(a[a.principal|((a.serie=='Rexach')&a.grupo.eq('Pick')&a.ajusta.eq(1)&a.vecindario.eq('principal'))],'serie area grupo n genes contrastes b_real b_media b_cola b li ls p holm5',5))
if __name__=='__main__':run()
