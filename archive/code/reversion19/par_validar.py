from comparar_pares import *
TR='O43617';FA='Q15102';FA2='P68402';LIS='P43034'
@lru_cache(None)
def top(group='frontal',n=10):
 t=tab('par_primero')
 return list(t.query("modelo=='local' and grupo==@group and orden<=@n")[['izq','der']].itertuples(index=False,name=None))
def reserve():
 return top('ocho',2)+top('cuatro',1)+top('frontal',1)+[(TR,None),(FA,None)]
def chosen():
 return list(dict.fromkeys(reserve()+top('frontal',10)+top('ocho',10)+top('cuatro',5)+[(VG,SC),(FA,FA2),(FA,LIS),(TR,FA2),(FA2,LIS),(FA2,None),(LIS,None),(VG,None),(SC,None)]))
def titles():
 h=labels()
 return {p:h.get(p,p) for pair in chosen() for p in pair if p}
def sig(a,b,l):
 return l.get(a,a)+('/'+l.get(b,b) if b else '')
def get_results():
 h=titles();rows=[];transfer=[];miss=[];univ=[]
 blocks=chosen()
 for k in FR+CHI+UW:
  src=source(k)
  d,t=frames(k)
  available=sorted({g for pair in blocks for g in pair if g in t and g})
  for model in ['local','simple','amplio','pre','nr','suma']:
   j,x,Z,adj=select(k,model)
   if model=='local':
    stats0=run_matrix(x.to_numpy(),j.libre,Z)
    for name in available:
     if name not in x:continue
     z=stats0.iloc[x.columns.get_loc(name)]
     univ.append(dict(area=k,uniprot=name,gen=h[name],m=len(x.columns),orden_pos=(stats0.r>z.r).sum()+1,orden_neg=(stats0.r<z.r).sum()+1,
       orden_p=(stats0.p<z.p).sum()+1,q=bh(stats0.p)[x.columns.get_loc(name)],**routine(z,name)))
   selected={}
   for t0,(left,right) in enumerate(blocks):
    lab=sig(left,right,h)
    U=lab in [sig(a,b,h) for a,b in top()]
    if left not in x or (right and right not in x):
     if model=='local':
      miss.append(dict(area=k,par=lab,izq=left,der=right,
        razon='ausente' if left not in t or (right and right not in t) else 'incompleta'))
     continue
    L=x[left];B=x[right] if right else 0
    selected[lab]=L-B
   df=pd.DataFrame(selected)
   if not len(df.columns):continue
   assert df.index.equals(j.index)
   out=run_matrix(df.values,j.libre,Z)
   for col,(left,right) in enumerate(blocks):
    lab=sig(left,right,h)
    if lab not in df:continue
    z=out.iloc[df.columns.get_loc(lab)]
    core=dict(area=k,fuente=src,modelo=model,par=lab,izq=left,der=right,n=len(j),n1=int(j.libre.sum()),n0=int(len(j)-j.libre.sum()))
    rows.append(dict(**core,modo='diferencia' if right else 'individual',**routine(z,lab)))
    if model=='local' and (left,right) in top() and k not in FR:transfer.append(dict(**core,orden=top().index((left,right))+1,**routine(z,lab)))
    if not right or (model not in ['local','nr'] and (left,right) not in reserve()):continue
    for how,l,r in [('izquierda',left,right),('derecha',right,left)]:
     X=np.c_[Z,st(x[r])]
     full=np.c_[X,j.libre]
     if np.linalg.matrix_rank(full)<full.shape[1] or (full*np.linalg.pinv(full).T).sum(1).max()>.994:continue
     zz=run_matrix(x[[l]].values,j.libre,X).iloc[0]
     rows.append(dict(**core,modo=how,**routine(zz,lab)))
  print(k,len(transfer),flush=True)
 g=pd.DataFrame(rows);t=pd.DataFrame(transfer);ut=pd.DataFrame(univ)
 assert len(t)<=60 and len(t)
 t['holm']=holm(list(t.p)+[1.]*(60-len(t)))[:len(t)]
 t['dir_p']=np.where(t.b>0,t.p/2,1-t.p/2)
 t['holm_dir']=holm(list(t.dir_p)+[1.]*(60-len(t)))[:len(t)]
 save(g,'par_sensibilidad');save(t,'par_transferencia');save(miss,'par_ausencias');save(ut,'par_individual')
 keep=g[g.par.isin([sig(a,b,h) for a,b in reserve()])&g.modo.isin(['diferencia','individual'])]
 print(keep.query("modelo=='local'").pivot(index='par',columns='area',values='r').round(3).to_string())
 print(keep.query("par=='TRAPPC3/PAFAH1B3'").pivot(index='modelo',columns='area',values='r').round(3).to_string())
 print(report(t.sort_values('p').head(9),'area par orden n r cambio p holm',6))
def audit():
 d=tab('par_primero')
 g=tab('par_sensibilidad')
 rows=[]
 for group in MULTI:
  for _,s in d[(d.grupo==group)&d.modelo.eq('local')].head(10).iterrows():
   for area in MULTI[group]:
    t=g[(g.modelo=='local')&(g.modo=='diferencia')&(g.area==area)&(g.izq==s.izq)&(g.der==s.der)]
    if not len(t):continue
    assert len(t)==1 and np.isclose(t.r.item(),s[area])
    rows.append(dict(grupo=group,area=area,orden=s.orden,error=abs(t.r.item()-s[area])))
 save(rows,'par_auditoria')
 print('auditados',len(rows),max(q['error'] for q in rows))
if __name__=='__main__':get_results();audit()
