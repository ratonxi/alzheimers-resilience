from tres_datos import *
LAY=['capa0','capa1','capa2']
def rankdiv(d,z,y,adj,N=19999,seed=42936):
 names=sorted(VUL);ids=[tuple(v) for v in combinations(names,3)]
 p=ids.index(tuple(sorted(REST)))
 f=d[[y]+adj].dropna()
 k=z.loc[f.index,names]
 X=np.column_stack([k[list(pair)].sum(axis=1).to_numpy() for pair in ids])
 X=np.log((X+.5)/(k.sum(axis=1).to_numpy()[:,None]-X+.5))
 assert np.allclose(X[:,p],d.loc[f.index,'BA'])
 Q=matrix(f,adj);H=np.eye(len(f))-Q@np.linalg.pinv(Q)
 M=H@X;M=M/np.linalg.norm(M,axis=0)
 y0=H@f[y].to_numpy();t=y0@M/np.linalg.norm(y0)
 rng=np.random.default_rng(seed);nge=0
 for a in range(0,N,2048):
  ind=rng.random((min(N-a,2048),len(y0))).argsort(axis=1)
  A=y0[ind]@H
  nge+=(np.abs(A@M).max(axis=1)>=abs(t[p])*np.linalg.norm(A,axis=1)-1.e-10).sum()
 r=pd.DataFrame({'tres':[' '.join(pair) for pair in ids],'r':t,'resultado':y})
 r['puesto']=stats.rankdata(-np.abs(t),method='min').astype(int)
 r['elegida']=r.tres.eq(' '.join(sorted(REST)))
 r.loc[r.elegida,'p_max120']=(nge+1)/(N+1)
 return r
def main():
 rows=[];sens=[];defs=[];rank=[];cover=[];neun=[]
 for name in ['ARN','ATAC','MERFISH','Multi']:
  x,z=get_d(name);d=x.loc[x.S.ge(50)]
  for label,h in [('todos',d),('mri',d[d.con_mri])]:
   cover.append(dict(fuente=name,muestra=label,n=len(h),sin_A=h.A.eq(0).sum(),sin_B=h.B.eq(0).sum(),sin_C=h.C.eq(0).sum(),SA=h.SA.sum()))
  for y,adj in [('memoria',ANAT),('NeuN_MTG',CLIN_N),('casi',ANAT),('AT8_MTG',CLIN_N),('cps',CLIN_N),('inferior',CORT)]:
   u=d[d.con_mri] if y in ['memoria','casi'] else d
   if len(u)<len(adj)+9:continue
   if name in ['ARN','ATAC'] and y in ['memoria','NeuN_MTG']:
    ranked=rankdiv(u,z,y,adj)
    rank.append(ranked.assign(fuente=name))
   for key in ['BA','BC','AC','VC','porcion','fA','fB','fC','fV','fS','pA','pB','pC','pV','pS']:
    num=19999 if y in ['memoria','NeuN_MTG'] and key=='BA' and name in ['ARN','ATAC'] else 0
    f=u[[key,y]+adj].dropna()
    if len(f)<len(adj)+8:continue
    r=prueba(f,key,y,adj,N=num)
    rows.append(dict(fuente=name,resultado=y,senal=key,**r))
    if key not in ['BA','porcion','fA','fB','fC','fV'] or name not in ['ARN','ATAC']:continue
    for setting,add in [('sin_SA',[]),('capas',LAY),('otras',COP_SEA),('reactividad',['int_gr']),('loc_tau',['AT8_MTG','placas_MTG']),('fraccion',['sst']),('tecnica',['lnS','ph','pmi','rin']),('solo_clinica',[]),('area',['lnarea_gr'])]:
     f=u[u.SA.eq(0)] if setting=='sin_SA' else u
     if setting=='solo_clinica' and y not in ['memoria','casi']:continue
     adj0=BASE_SEA if setting=='solo_clinica' else list(dict.fromkeys(adj+add))
     if y in adj0:continue
     r=prueba(f,key,y,adj0)
     sens.append(dict(fuente=name,resultado=y,senal=key,ajuste=setting,**r))
  for loc in ['gr','alta','profunda','delta']:
   for tag,control in [('int','logD'),('logD','int'),('strong','logD'),('weak','logD')]:
    y=tag+'_'+loc
    for key in ['porcion','BA','fA','fB','fC','fV']:
     for setting,adj,f in [('directo',CLIN_N,d),('mutuo',CLIN_N+[control+'_'+loc],d),('capas',CLIN_N+[control+'_'+loc]+LAY,d),('sin_SA',CLIN_N+[control+'_'+loc],d[d.SA.eq(0)])]:
      if loc!='gr' and key not in ['porcion','BA'] and setting!='mutuo':continue
      if len(f)<len(adj)+10:continue
      num=19999 if loc=='gr' and tag in ['logD','int'] and setting=='mutuo' and name in ['ARN','ATAC'] and key=='porcion' else 0
      r=prueba(f,key,y,adj,N=num)
      neun.append(dict(fuente=name,resultado=y,senal=key,ajuste=setting,**r))
  print(name,len(d),flush=True)
 a=pd.DataFrame(rows);s=pd.DataFrame(sens);n=pd.DataFrame(neun)
 for t in (a,s,n):t['q_global']=bh(t.p)
 f=a[a.p_perm.notna()].copy();g=n[n.p_perm.notna()].copy()
 for t in (f,g):
  assert len(t)==4
  t['holm']=holm(t.p);t['holm_perm']=holm(t.p_perm)
  print(report(t,'fuente resultado senal n r p holm holm_perm mejora',4))
 save(a,'tres_efectos');save(s,'tres_robustez');save(n,'neu_cruces')
 save(f,'tres_principal');save(g,'neu_principal');save(cover,'tres_cobertura')
 rank=pd.concat(rank,ignore_index=True);save(rank,'tres_particiones')
 print(report(rank[rank.elegida],'fuente resultado puesto r p_max120'))
if __name__=='__main__':main()
