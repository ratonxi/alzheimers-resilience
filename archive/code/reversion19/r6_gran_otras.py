from r6_granulos import *
from r6_nuevas_otras import plan,assign
from r6_nuevas import fit
from r6_diez_sea import allz,SELECT,SEEDS
from fuentes_extra import new
from r6_maduro_lee import baseframe
def extra():
 w=new('12963381',4)
 a=w.get_sheet_by_index(1).to_python()
 df=pd.DataFrame(a[1:],columns=a[0]).set_index('Unique identifier')
 s=baseframe();assert set(s.muestra)==set(df.index)
 d=s[['muestra','unidad','region','tc','x' if 'x' in s else 'dx']].drop_duplicates()
 z=d.join(df[['Donor ID','Assay','NFTs in sample','Amyloid in sample','Brain region']],on='muestra')
 assert (z.tc==z.Assay).all() and z.unidad.nunique()==46 and z.groupby('unidad')['Donor ID'].nunique().eq(1).all()
 ut=z.groupby(['unidad','region'])[['NFTs in sample','Amyloid in sample']].nunique()
 assert ut.eq(1).all().all()
 f=z.set_index(['unidad','region'])[['NFTs in sample','Amyloid in sample']].eq('Yes').groupby(level=[0,1]).first()
 out=[]
 for c in ['modelo','firme','autor']:
  t=s[s.qc].copy()
  if c=='firme':t=t[t.sel]
  t['group']=t.cl if c!='autor'else t.ac
  tn=t.groupby(['unidad','region','group'],observed=True).size().unstack(fill_value=0)
  for cl in ['S-E','P-E','S','E','P','totales']:
   for cut in [5,10,20]:
    if cl=='totales'and (cut!=5 or c!='modelo'):continue
    ix=f.index if cl=='totales'else tn.index[tn[list(WAYS[cl])].min(axis=1)>=cut]
    v=f.loc[ix]
    g=v.groupby(level=0).nunique()
    out.append(dict(modo=c,clase=cl,corte=cut if cl!='totales'else 0,personas=len(g),zonas=len(v),dos_o_mas=int((v.groupby(level=0).size()>1).sum()),ovillos=int(v.iloc[:,0].sum()),cambia_ovillo=int(g.iloc[:,0].eq(2).sum()),cambia_amiloide=int(g.iloc[:,1].eq(2).sum())))
 save(out,'r6_gran_otras_local')
def local(d,k):
 s1=k=='297004'
 return d.modo.eq('autor' if s1 else 'modelo')
def y0(q,x,how,a,mode,cut,labels):
 d,z,low=rowset(q,x,how,a,mode,cut,labels)
 if len(d)<4:return
 g=[]
 for i,wi in how.items():
  t=q[q.modo.eq(mode)&q.clase.eq(i)&q.region.eq(a)&q.nuc.ge(cut)&q.dx.isin(labels)]
  y=x.loc[t.index].set_axis(t.idp).loc[d.index]
  v=allz(y,t.set_index('idp').lib.loc[d.index])
  g.append(v*wi)
 f=sum(g)
 keep=f.columns.intersection([BASE,'quita_VGF','suma','otras_ves','procesa_ves','gr','ves','SST_ves','VGF_ves','SCG2_ves','SCG3_ves','NRXN3_rel','SST','GAD2','SLC32A1','VGF','RPH3A','RPH3A_pre','NRXN3','VGAT_GAD']+PAIR)
 assert np.allclose(f[BASE],sum(w*(z[j][G].mean(axis=1)-z[j][V].mean(axis=1))for j,w in how.items()))
 return d,f[keep]
def uk():
 q,x=load('297004',allg=True);x=x[x.columns.intersection(G0+CARGO+G+V)]
 rows=[]
 for lab,how in WAYS.items():
  for mode in ['autor','autor_qc','alternativa','modelo','segura','consenso']:
   res=y0(q,x,how,'MTG',mode,10,['AD','control'])
   if not res:continue
   d,f=res
   tests=[('dx','principal'),('tau','principal'),('tau','dentro_AD'),('tau','diagnostico'),('tau','beta')]
   if mode=='autor':
    tests+=[(k,'principal')for k in ['amyloid','phf','Braak','densidad']]+[(k,v)for k in ['dx','tau']for v in ['sin','PMD','captura','sin_profundidad']]
   for k,v in tests:
    for g in (f.columns if mode=='autor' else [BASE,'gr','ves']):
     res=fit(d,list(how),f[g],k,v)
     if not res:continue
     rows.append(dict(clase=lab,modo=mode,senal=g,variable=k,ajuste=v,**res))
  print(lab,len(rows),flush=True)
 a=pd.DataFrame(rows);a['q']=bh(a.p.fillna(1))
 ix=a.senal.eq(BASE)&a.clase.isin(MAIN)&a.variable.isin(['dx','tau'])&a.ajuste.eq('principal')&a.modo.eq('autor')
 assert ix.sum()==8
 a.loc[ix,'holm8']=holm(a.loc[ix,'p'])
 g=tab('r6_granulos_datos')
 v=g[g.serie.eq('297004')&g.version.eq('base')&g.senal.eq(BASE)].set_index('clase')
 z=a[a.modo.eq('autor')&a.variable.eq('dx')&a.ajuste.eq('principal')&a.senal.eq(BASE)].set_index('clase')
 assert np.allclose(v.b,z.loc[v.index].b)
 save(a,'r6_gran_otras_UK')
 print(report(a[ix|((a.senal==BASE)&a.clase.eq('S-E')&a.modo.eq('autor')&a.ajuste.isin(['dentro_AD','diagnostico','beta']))],'clase variable ajuste n r b p holm8',4))
def prepare(k,q,x,lab,a,grp,ref,mode,cut):
 how=WAYS[lab]; u=[]
 for area in a.split('-'):
  w=y0(q,x,how,area,mode,cut,[grp,ref])
  if not w:return
  u.append(w)
 idx=u[0][0].index
 if len(u)>1:idx=idx.intersection(u[1][0].index)
 if len(idx)<6:return
 d=u[0][0].loc[idx]
 m=d.dx.eq(grp).values.astype(float)
 if min(sum(m),sum(1.-m))<2:return
 cc=pd.DataFrame({str(i):d['dep'+str(i)]for i in how},index=idx)
 z=u[0][1].loc[idx]
 if len(u)>1:
  w=u[1][0].loc[idx]
  assert d.dx.equals(w.dx)
  cc-=pd.DataFrame({str(i):w['dep'+str(i)]for i in how},index=idx)
  z-=u[1][1].loc[idx]
 cc=cc.rank()
 if k in PRIMARY and (a,grp,ref)==PRIMARY[k] and mode=='modelo' and cut==5:
  for i in how:
   sl=q[q.modo.eq(mode)&q.clase.eq(i)&q.region.eq(a)&q.nuc.ge(cut)&q.dx.isin([grp,ref])].set_index('idp')
   cc[str(i)]=sl.dep.rank().loc[idx]
 H,df=component(cc,list(cc))
 if df<2 or np.linalg.norm(H@m)<1.e-6:return
 n=len(m);x1=int(m.sum())
 r0=unit(H@m);V0=unit(H@stats.rankdata(z.values,axis=0))
 r=r0@V0;b=m@H@z.values/(m@H@m)
 perm,exact=assign(n,x1)
 zz=unit(H@perm.T).T
 count=(abs(zz@V0)>=abs(r)[None,:]-1.e-9).sum(axis=0)
 p=(count+int(not exact))/(len(perm)+int(not exact))
 v=pd.DataFrame(dict(senal=z.columns,r=r,b=b,p=p,delta=z.loc[m>0].mean(axis=0).to_numpy()-z.loc[m<1].mean(axis=0).to_numpy(),n=n,exp=x1,ref_n=n-x1,df=df,exact=exact,combinaciones=len(perm),degeneradas=(np.linalg.norm(zz,axis=1)<.9).sum(),grupo=grp,ref=ref,area=a,clase=lab,modo=mode,corte=cut,serie=k))
 v['cambio']=100*np.expm1(v.b*np.log(2.))
 return v
def others():
 rows=[]
 for k in ['Rexach','222494','243292','272082','287652']:
  q,x=load(k,allg=True);x=x[x.columns.intersection(G0+CARGO+G+V)]
  for a,grp,ref in plan(k):
   for cl in (['S','P','S-P']if k=='287652'else list(WAYS)):
    for mode,c in [('modelo',5)]+([('segura',5),('modelo',10)]if '-'not in a else []):
     v=prepare(k,q,x,cl,a,grp,ref,mode,c)
     if v is not None:rows.append(v)
  print(k,len(rows),flush=True)
 v=pd.concat(rows,ignore_index=True);v['q']=bh(v.p);save(v,'r6_gran_otras_DX_calculo')
 u=v[v.senal.eq(BASE)&v.modo.eq('modelo')&v.corte.eq(5)]
 g=tab('r6_granulos_datos')
 g=g[g.version.eq('base')&g.senal.eq(BASE)]
 for k,(a,p,r)in PRIMARY.items():
  if k=='297004':continue
  t=u[u.serie.eq(k)&u.area.eq(a)&u.grupo.eq(p)&u.ref.eq(r)].set_index('clase')
  f=g[g.serie.eq(k)].set_index('clase')
  assert np.allclose(t.loc[f.index].b,f.b)and np.allclose(t.loc[f.index].r,f.r),k
 v.loc[u.index,'holm']=holm(u.p)
 save(v,'r6_gran_otras_DX')
 print(report(u[((u.clase=='S-E')&~u.area.str.contains('-'))|u.serie.eq('287652')],'serie clase area grupo ref n cambio r p',4))
if __name__=='__main__':extra();uk();others()
