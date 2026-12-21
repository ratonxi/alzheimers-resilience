from transferir import *
def both(t,adj,lot,key='ATP8A1',other='TMEM30A',transform=False):
 feat=['lote'] if lot else []
 u=t.dropna(subset=[key,other]+adj)
 if lot:u=mix(u,key)
 if len(u)<8:return None
 w=covars(u,feat+adj)
 if len(u)-len(w.T)<6:return None
 if transform:
  u=u.copy()
  for k in [key,other]:u[k]=u[k].rank()
 if np.linalg.matrix_rank(np.c_[w,u[key]])!=w.shape[1]+1:return None
 X=np.c_[w,u[key]]
 if (X*np.linalg.pinv(X).T).sum(axis=1).max()>.994:return None
 z=run_matrix(u[[other]].values,u[key],w).iloc[0].to_dict()
 dv=np.linalg.norm((np.eye(len(u))-w@np.linalg.pinv(w))@(u[key]-u[other]).values)
 return {**z,'n':len(u),'sd_diff':dv/np.sqrt(len(u)-w.shape[1])}
def subgroup(z,feat,lot):
 # Heterogeneity of the conditional slope in AsymAD vs AD, not of raw quantities.
 cols=feat+['libre','ATP8A1']
 u=z.copy()
 u['producto']=(u.ATP8A1-u.ATP8A1.mean())*(u.libre-u.libre.mean())
 return both(u,cols,lot,'producto','TMEM30A')
def test():
 rows=[];co=[];terms=[];ct=[];loc=[]
 for src,k,t,lot in cached():
  for m,cc in controls(src):
   if m not in ['simple','local','amplio','interno']:continue
   for mode,extra in [('marginal',[]),('grupo',['libre']),('sinapsis',['libre','PRE']),('amplio',['libre','PRE','NRN1'])]:
    for key in ['ATP8A1']+(['A1iso','A1can'] if src=='Johnson' and mode=='sinapsis' else []):
     a=both(t,cc+extra,lot,key)
     if a:
      r=both(t,cc+extra,lot,key,transform=True)
      rows.append(dict(fuente=src,area=k,modelo=m,modo=mode,senal=key,grupo='conjunto',r_rangos=r['r'] if r else None,**a))
   for g,u in t.groupby('libre'):
    for tag,extra in [('marginal',[]),('sinapsis',['PRE'])]:
     a=both(u,cc+extra,lot)
     if a:rows.append(dict(fuente=src,area=k,modelo=m,modo=tag,senal='ATP8A1',grupo='sin_demencia' if g else 'con_demencia',**a))
   for tag,extra in [('marginal',[]),('sinapsis',['PRE'])]:
    a=subgroup(t,cc+extra,lot)
    if a:terms.append(dict(fuente=src,area=k,modelo=m,modo=tag,**a))
   if m not in ['simple','local']:continue
   for ref in list(REFC)+['NRN1','VGF','NPTX2','PLD3','ATG9A']:
    if ref not in t or not t[ref].notna().all():continue
    for how in ['razon','ajuste']:
     a=t.assign(v=t.flip-t[ref] if how=='razon' else t.flip)
     f=fit_block(a,cc+([ref] if how=='ajuste' else []),['v'],lot=lot)
     if f:co.append(dict(fuente=src,area=k,modelo=m,modo=how,referencia=ref,**f[0]))
   for key,extra in [('flip',[]),('flip',['PRE']),('ATP8A1',['PRE','TMEM30A']),('TMEM30A',['PRE','ATP8A1'])]:
    a=both(t,cc+['libre']+extra,lot,key,'NRN1')
    if a:ct.append(dict(fuente=src,area=k,modelo=m,senal=key,ajuste=','.join(extra),**a))
   if m=='local':
    cand=['appAB'] if src=='Johnson' else ['APP17solo','tau354']
    for marker in cand:
     others=[f for f in cc if f!=marker]+['libre']
     for signal in ['flip','ATP8A1','TMEM30A','razon_flip','R_flip','nr_flip','R_NR','PRE','liberacion','R_liberacion','PLD3','ATG9A']:
      target='R_PRE' if signal=='R_NR' else signal
      if target not in t:continue
      a=both(t,others,lot,marker,target)
      if a:loc.append(dict(fuente=src,area=k,senal=signal,marcador=marker,**a))
 return [pd.DataFrame(i) for i in [rows,co,terms,ct,loc]]
def main():
 rows,co,terms,ct,loc=test()
 terms['q']=bh(terms.p)
 for n,t in zip(['juntas','referencias','interaccion','cruza_nr','lesion'],[rows,co,terms,ct,loc]):save(t,'flipa_'+n)
 print(report(rows.query("senal=='ATP8A1' and modelo=='local' and grupo=='conjunto' and modo=='sinapsis'"),'area n b r p r_rangos sd_diff',5))
 print(report(terms.query("modelo=='local' and modo=='sinapsis'"),'area n b r p q',5))
 print(report(ct.query("modelo=='local' and senal=='flip' and ajuste=='PRE'"),'area n r p',4))
 print(report(loc.query("marcador=='tau354' and senal=='R_flip'"),'area r p',4))
if __name__=='__main__':main()
