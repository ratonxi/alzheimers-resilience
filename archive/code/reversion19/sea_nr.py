from sea_datos import *
NREF=['SYN1','SYN2','SYT1','STXBP1']
NGLU=['L23-IT','L4-IT','L5-IT','L6-IT']
NREG={'MTG':V3,'DFC':V3,'ITG':HT,'STG':HT,'V1C':HT}
SIGNALS=['NRN1','R_PRE']
@lru_cache(maxsize=64)
def component(stem,area,method=None):
 method=method or NREG[area]
 q,m=counts(stem,area,method=method)
 q,_,a=norm(q,m,cutoff=50,add=.5)
 q['NRN1']=a.NRN1;q['PRE']=a[NREF].mean(axis=1)
 q['R_PRE']=q.NRN1-q.PRE
 q['R_GRIA']=q.NRN1-a[['GRIA1','GRIA2','GRIA3']].mean(axis=1)
 q['R_E']=q.NRN1-a[['MAP2','RBFOX3','SLC17A7']].mean(axis=1)
 q['positivo']=m.NRN1.gt(0).astype(float)
 q['n_umi_nr']=m.NRN1
 c=clin()
 for s in ['AT8','NeuN','placas','nAT8']:q[s]=c[s+'_'+area]
 return q.copy()
def view(stem,zone,method=None):
 if '-' in zone:
  a,b=zone.split('-')
  assert NREG[a]==NREG[b] or method is not None
  u=component(stem,a,method);v=component(stem,b,method)
  both=u.index.intersection(v.index)
  q=u.loc[both]-v.loc[both]
 else:q=component(stem,zone,method)
 d=clin().join(q,how='inner')
 assert len(d)==len(q)
 return d
def tested(d,x,y,cc):
 keep=d[[x,y]+list(cc)].dropna()
 if len(keep)<len(cc)+14:return None
 w=keep.to_numpy(dtype=float)
 if not np.isfinite(w).all() or np.linalg.matrix_rank(np.c_[np.ones(len(w)),w])!=w.shape[1]+1:return None
 W=matrix(keep,[x]+cc)
 if np.max(np.sum(W*np.linalg.pinv(W).T,axis=1))>.999:return None
 fit=regress(keep,x,y,cc)
 z=keep.rank()
 if np.linalg.matrix_rank(matrix(z,[x]+cc))==len(cc)+2:
  try:
   r=regress(z,x,y,cc)
   fit.update(r_rangos=r['r'],p_rangos=r['p'])
  except AssertionError:pass
 fit['sdx']=keep[x].std()
 fit['sdy']=keep[y].std()
 fit['tip']=fit['b']*fit['sdx']/fit['sdy']
 fit['controles']=','.join(cc)
 return fit
def planned(stem,zone,method=None):
 d=view(stem,zone,method);m=d[d.con_mri]
 p=[]
 g=['placas','prof'] if '-' in zone else ['placas','edad','mujer','prof']
 for x in SIGNALS:
  for what,u,a,b,c in [('histologia',d,'AT8',x,g),('memoria',m,x,'memoria',ANAT)]:
   r=tested(u,a,b,c)
   if r is None:continue
   main=(stem=='L23-IT' and method is None and (zone=='MTG' or (zone=='MTG-DFC' and what=='histologia')))
   p.append(dict(clase=stem,region=zone,tipo=what,senal=x,confirmacion=int(main),**r))
 return p
def run():
 rr=[];ct=[]
 for stem in NGLU:
  for zone in list(NREG)+['MTG-DFC','ITG-STG']:
   z=view(stem,zone)
   if '-' not in zone:
    ct.append(dict(clase=stem,region=zone,n=len(z),nucleos=z.n.sum(),mediana=z.n_umi_nr.median(),positivos=z.positivo.sum(),con_anatomia=z.con_mri.sum(),con_at8=z.AT8.count()))
   rr+=planned(stem,zone)
 allr=pd.DataFrame(rr)
 pri=allr[allr.confirmacion.eq(1)].copy()
 assert len(pri)==6
 pri['holm']=holm(pri.p)
 sec=allr[~allr.confirmacion.eq(1)].copy()
 sec['q']=bh(sec.p);sec['holm']=holm(sec.p)
 for q,n in [(pri,'principal'),(sec,'replica'),(ct,'cobertura')]:save(q,'sea_nr_'+n)
 print(report(pri,'region tipo senal n r p holm mejora r_rangos p_rangos palanca',4))
 print(report(sec[sec.region.isin(['ITG','ITG-STG'])&sec.clase.eq('L23-IT')],'region tipo senal n r p q mejora r_rangos',4))
 print(report(sec.nsmallest(10,'p'),'clase region tipo senal n r p q mejora r_rangos',4))
if __name__=='__main__':run()
