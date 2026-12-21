from receptores import *
def permutations_exact(y,x,tail=('bilateral',)):
 y=np.asarray(y,dtype=float);x=np.asarray(x,dtype=float)
 if y.ndim==1:y=y[:,None]
 assert np.isfinite(y).all()
 lev,c=np.unique(x,return_counts=True)
 assert 2<=len(lev)<=3 and np.isfinite(lev).all()
 n=len(x);y=y-y.mean(0)
 v=(x-x.mean())@y;h=(x-x.mean())@ (x-x.mean())
 test=np.abs(v)-1.e-11*np.maximum(np.abs(v),1.)
 lo=int(c[0]);hi=int(c[-1]) if len(lev)>2 else 0
 mid=lev[1];k=0
 idx0=np.array(list(combinations(range(n),lo)),int)
 idx2=np.array(list(combinations(range(n-lo),hi)),int)
 ge=np.zeros_like(v,int)
 for r in range(0,len(idx0),48):
  subset=idx0[r:r+48]
  a=np.ones((len(subset),n),bool)
  a[np.arange(len(subset))[:,None],subset]=False
  rest=np.nonzero(a)[1].reshape(len(subset),n-lo)
  # Multiply the same response matrix by all label vectors for this block.
  Z=np.zeros((len(idx2),n-lo),float)
  Z[np.arange(len(Z))[:,None],idx2]=lev[-1]-mid
  t=(lev[0]-mid)*y[subset].sum(1)[:,None,:]+ Z@y[rest]
  ge+=(np.abs(t)>=test).sum((0,1))
  k+=len(t)*len(Z)
 assert k==math.comb(n,lo)*math.comb(n-lo,hi)
 return k,ge,ge/k,v/h

def addcheck(p,q):
 logp=np.log(q)
 p['comun_prot']=(p.pE+p.pI)*.5
 p['sinapticas']=logp[COMUNES].mean(axis=1)
 for lab,v in [('E','e_log'),('I','i_log')]:
  for div in [lab,lab+'V']:
   p[v+'_p'+div]=p[v]-p['p'+div]
  p[v+'_presin']=p[v]-p.sinapticas
  p['p'+lab+'_presin']=p['p'+lab]-p.sinapticas
 for gene in ['DLG4','GPHN','NLGN2','SLC12A5','SLC32A1','GABARAPL2','NPTXR','NPTX1','GAD1','GAD2']:
  p[gene]=logp[gene]
  p[gene+'_presin']=p[gene]-p.sinapticas
 p['andamios']=p.DLG4-p.GPHN
 p['balance_andamios']=p.balance-p.andamios
 return p

def eqstats(z,y,adj=(),x='estadio',delta=2):
 r=regress(z,x,y,adj)
 rr=dict(y=y,x=x,ajuste=' + '.join(adj) or 'sin',delta=delta,**r)
 if y!='rmp':rr.update(scale(r,delta))
 return rr
def curated(data,name):
 out=pd.DataFrame(data)
 mask=out.serie.eq('T_prot')
 if mask.any():
  save(out[mask].assign(estado='RETIRADO. Enlace incompatible. No interpretar.'),'RETIRADO_'+name)
 save(out[~mask].copy(),name)
def analysis():
 d,t,h,b,p,q,a=datasets()
 _,tt,hh,bb,pp,qq,aa=datasets(True)
 assert np.allclose(b[['comun','balance']],bb[['comun','balance']]) and np.allclose(p.balance_masa,pp.balance_masa)
 assert a.diferencia.abs().max()<.0006
 save(pd.concat([a.assign(lectura='resumen'),aa.assign(lectura='literal')]),'recepcion_medias')
 p=addcheck(p,q)
 patt=parietal()
 par=patt.loc[patt.Dx.ne('DS')]
 checks=[]
 for g,w in [('T',t),('H',h),('H_literal',hh),('P',par)]:
  checks.append(dict(region=g,n=len(w),mediana_error=w.diferencia.abs().median(),
   spearman=stats.spearmanr(w.balance,w.separado).statistic,r=w.balance.corr(w.separado),
   distintos=(w.n_B!=w[['n_i','n_e']].max(axis=1)).sum() if 'n_B' in w else np.nan))
 save(checks,'recepcion_cabecera')
 mass=[k for k in p.columns if k not in t.columns]
 prot=pd.DataFrame({'marcador':q.columns,'n':q.notna().sum().to_numpy()})
 prot['panel']=np.select([prot.marcador.isin(EGENES),prot.marcador.isin(IGENES),prot.marcador.isin(COMUNES),prot.marcador.isin(mass)],['AMPA','GABA','presin','secundario'],default='otros')
 save(prot,'recepcion_disponibles')
 desc=[];comp=[];main=[];sens=[]
 core=['balance','comun','separado','e_log','i_log','diferencia','rmp']
 for g,w,ys in [('T-H',b,core),('T-H literal',bb,core),('T',t,core),('H',h,core),('T_pares',t.loc[b.index],core),('H_pares',h.loc[b.index],core),('T_prot',p,core+mass),('P',par,[v for v in core if v!='rmp']+['AMPA','AMPA_I'])]:
  valid=[y for y in ys if w[y].notna().all()]
  if g in ['T-H','T-H literal','T_prot','P','T']:
   k,num,pe,beta=permutations_exact(w[valid],w.estadio)
   perm={name:dict(asignaciones=k,extremos=num[j],p_exacta=pe[j],b_exacta=beta[j]) for j,name in enumerate(valid)}
  else:perm={}
  for y in ys:
   complete=w.dropna(subset=[y])
   for dx,z in complete.groupby('Dx'):
    v=z[y]
    desc.append(dict(serie=g,y=y,grupo=dx,n=len(z),media=v.mean(),sd=v.std(),mediana=v.median(),geometrica=np.exp(v.mean()) if y!='rmp' else np.nan))
   if len(complete)<7 or complete.groupby('Dx').size().min()<2 or len(complete.Dx.unique())<len(w.Dx.unique()):continue
   row=dict(serie=g,**eqstats(w,y),**perm.get(y,{}))
   if y in perm:assert np.isclose(row['b'],row['b_exacta'],atol=1.e-9)
   comp.append(row)
   if (g,y) in [('T-H','balance'),('T-H','comun'),('T_prot','balance_masa')]:main.append(row)
   if y in core or y in ('balance_masa','separado_masa','masa','masa5','media5','balance_masa5','balance_media5','andamios','pE','pI','e_log_pE','i_log_pI','AMPA','AMPA_I'):
    for u,v in [(0,2),(0,1),(1,2)]:
     pair=complete.loc[complete.estadio.isin([u,v])]
     if pair.estadio.nunique()<2 or len(pair)<5:continue
     rp=eqstats(pair,y,delta=v-u)
     if g in ['T-H','T_prot','P','T'] and len(pair)<=14:
      k,a0,pe0,_=permutations_exact(pair[y],pair.estadio)
      rp.update(asignaciones=k,extremos=a0[0],p_exacta=pe0[0])
     sens.append(dict(serie=g,contraste=G[u]+'-'+G[v],**rp))
 assert len(main)==3
 out=pd.DataFrame(main)
 valid=out.serie.ne('T_prot')
 assert valid.sum()==2
 for key,adj in [('p','p_holm'),('p_exacta','exacta_holm')]:
  out[adj]=holm(out[key].where(valid,1.0))
  out.loc[valid,adj+'_dos']=holm(out.loc[valid,key])
  out.loc[~valid,adj]=np.nan
 curated(out,'recepcion_principal');curated(comp,'recepcion_componentes');curated(desc,'recepcion_grupos')
 curated(sens,'recepcion_pares_dx')
 print(report(out[out.serie.ne('T_prot')],'serie y n b li ls p p_holm p_exacta exacta_holm cambio cambio_li cambio_ls mismo_signo',5))
 sec=[]
 for g,w,ys in [('T-H',b,['balance','comun','separado','e_log','i_log','diferencia']),('T_prot',p,['balance_masa','separado_masa','balance_masa5','balance_media5','balance','separado','comun','i_log','e_log'])]:
  for y in ys:
   for x,delta in [('estadio',2),('test',10),('braak',3)]:
    zz=w.copy()
    for adj in [[],['edad','mujer'],['rmp'],['edad','mujer','rmp']]:
     if x=='estadio' and not adj:continue
     sec.append(dict(serie=g,**eqstats(zz,y,adj,x,delta)))
   if g=='T_prot':
    for adj in [['sinapticas'],['masa'],['masa5'],['media5'],['andamios'],['pE'],['pI'],['pE','pI']]:
     if '_' in y and y not in ['e_log','i_log'] and 'sinapticas' not in adj:continue
     if w[adj].dropna().shape[0]<10:continue
     sec.append(dict(serie=g,**eqstats(w,y,adj)))
 curated(sec,'recepcion_sensibilidad')
if __name__=='__main__':analysis()
