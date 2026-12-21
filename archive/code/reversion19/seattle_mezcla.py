from seattle_balance import *
TAGS=['observada','pesos_fijos','expresion_fija','cambio_expresion','cambio_pesos']
def split(stems,reg):
 g,p=variables();d0={s:nucleus(s,reg) for s in stems}
 idx=d0[stems[0]][0].index
 for q,x in d0.values():idx=idx.intersection(q.index)
 if len(idx)<15:return
 c=np.stack([m.loc[idx].to_numpy(dtype=float) for q,m in d0.values()],axis=1)
 sizes=np.stack([q.loc[idx,'n'].to_numpy(dtype=float) for q,m in d0.values()],axis=1)
 reads=np.stack([q.loc[idx,'suma_X'].to_numpy(dtype=float) for q,m in d0.values()],axis=1)
 cpm=c/reads[:,:,None]*1.e6
 counts=pd.DataFrame(c.sum(axis=1),columns=g,index=idx)
 z=d0[stems[0]][0].loc[idx].copy()
 z['prof']=np.log(reads.sum(1)/sizes.sum(1))
 z['ln']=np.log(sizes.sum(1))
 z['n']=sizes.sum(1)
 for what,v in [('nucleos',sizes),('lecturas',reads)]:
  w=v/v.sum(axis=1,keepdims=True)
  meanw=w.mean(axis=0)
  meanx=cpm.mean(axis=0)
  obs=(cpm*w[:,:,None]).sum(axis=1)
  fixedw=(cpm*meanw[None,:,None]).sum(axis=1)
  fixedx=w@meanx
  null=meanw@meanx
  if what=='lecturas':assert np.allclose(obs,c.sum(1)/reads.sum(1)[:,None]*1.e6)
  meta=join0(z)
  for pseudo in [.5,.1,2.]:
   frames=[express(pd.DataFrame(h,columns=g),pseudo).to_numpy() for h in [obs,fixedw,fixedx,null[None,:]]]
   o,a,b,v0=frames
   E=.5*((a-v0)+(o-b))
   M=.5*((b-v0)+(o-a))
   assert np.allclose(E+M,o-v0,atol=1.e-12)
   out={nm:pd.DataFrame(h,index=idx,columns=g+p) for nm,h in zip(TAGS,[o,a,b,E,M])}
   yield what,pseudo,meta,out,counts
def stats_parts(a,sub,cols,cc):
 X=matrix(sub,list(cc));H=np.eye(len(sub))-X@np.linalg.pinv(X)
 def val(tag):return H@a[tag].loc[sub.index,cols].to_numpy()
 f,e,m=[val(k) for k in ['observada','cambio_expresion','cambio_pesos']]
 assert np.allclose(e+m,f,atol=2.e-9)
 var=(f*f).sum(0);ve=(e*e).sum(0);vm=(m*m).sum(0);cov=(e*m).sum(0)
 keep=(var>1.e-13)&(ve>1.e-13)&(vm>1.e-13)
 def corr(z):
  x=np.asarray(z)
  return (f*x).sum(0)/np.maximum(1.e-18,np.sqrt(var*(x*x).sum(0)))
 with np.errstate(divide='ignore',invalid='ignore'):
  z=pd.DataFrame(dict(senal=cols,n=len(sub),var_total=var/(len(sub)-X.shape[1]),var_E=ve/(len(sub)-X.shape[1]),var_M=vm/(len(sub)-X.shape[1]),cov_EM=cov/(len(sub)-X.shape[1]),
   peso_E=(ve+cov)/var,peso_M=(vm+cov)/var,cor_EM=cov/np.sqrt(ve*vm),r_exp=corr(e),r_mez=corr(m),r_pesos_fijos=corr(val('pesos_fijos')),r_expresion_fija=corr(val('expresion_fija'))))
 assert np.allclose((z.peso_E+z.peso_M)[keep],1)
 return z.loc[keep].copy()
def run():
 g,p=variables();key=list(dict.fromkeys(' '.join(PRIMARY).replace('/',' ').split()+PRIMARY))
 signal=key+['PDHA1','VGF','CAP2','CBR1','PRKCE','SST','NRN1','GRIA2','VGF/SCG2','CAP2/CBR1','PDHA1/HNRNPR','GRIA2/GLO1']
 rows=[];analysis=[];info=[]
 for label,stems in GROUPS.items():
  print(label,flush=True)
  for reg in REGS:
   for what,pseudo,meta,parts,ct in split(stems,reg):
    if pseudo!=.5 and (label not in ['todas','neuronas','mixta'] or reg not in REGION0):continue
    cols=signal if pseudo==.5 else key
    base=dict(panel=label,region=reg,ponderacion=what,offset=pseudo)
    for name,q,cc in [('total',meta,[]),('tecnico',meta,['edad','mujer','prof']),('MRI',meta[meta.con_mri],RATIO if 'ITG' in reg else ANAT)]:
     a=q.dropna(subset=cc)
     if len(a)<len(cc)+10:continue
     desc=stats_parts(parts,a,cols,cc)
     desc['lectura_min']=[min(ct.loc[a.index,v].median() for v in m.split('/')) for m in desc.senal]
     rows.append(desc.assign(**base,ajuste=name))
    if reg not in REGION0 or label not in ['mixta','todas','neuronas','excitadoras']:continue
    for how,y,cc in [('clinica','memoria',RATIO if reg=='ITG' else ANAT),('tau','AT8',['placas','prof','edad','mujer']),('densidad','NeuN',['prof','edad','mujer'])]:
     q=meta[meta.con_mri] if y=='memoria' else meta
     for tag,m in parts.items():
      ss=one(q.join(m[cols]),cols,ct,y,cc,base|dict(modelo=how,escenario=tag))
      if ss is None:continue
      analysis.append(ss)
    if pseudo==.5:
     for stem in stems:
      z=[nucleus(s,reg)[0].loc[meta.index,('n' if what=='nucleos' else 'suma_X')] for s in stems]
      rat=z[stems.index(stem)]/sum(z)
      info.append(base|dict(clase=stem,n=len(meta),peso=rat.mean(),sd=rat.std()))
 u=pd.concat(rows,ignore_index=True);v=pd.concat(analysis,ignore_index=True)
 v['holm']=holm(v.p_filtrada);v['q']=bh(v.p_filtrada)
 save(u,'sea_reparto');save(v,'sea_reparto_resultado');save(info,'sea_reparto_pesos')
 print(report(u.query("panel=='todas' and ponderacion=='nucleos' and offset==0.5 and ajuste=='total' and senal in @PRIMARY and region in ['ITG','MTG']"),'region senal n lectura_min var_E var_M cov_EM peso_E peso_M r_pesos_fijos r_expresion_fija',4))
 print(report(v.nsmallest(3,'p_filtrada'),'panel region senal escenario ponderacion modelo r p q',5))
if __name__=='__main__':run()
