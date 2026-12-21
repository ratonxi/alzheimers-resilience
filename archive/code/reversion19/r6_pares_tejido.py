from r6_granulos import *
from r6_somas_226901 import files,scales,take,cmp
from r6_rsrp_pares import edges,metric
from r6_puente_lee import frontal
from r6_somas import signo
GR='VGF_SCG'
GLIAL={'astro':['GFAP','SLC1A2','SLC1A3','AQP4','ALDH1L1'],'micro':['AIF1','C1QA','C1QB','TYROBP','CX3CR1','P2RY12'],'oligo':['MBP','MOG'],'exc':['SLC17A7','CAMK2A'],'neuro':['RBFOX3','NEFL','NEFM','STMN2']}
KEEP=list(dict.fromkeys(G+V+GENES+SEEDS+sum(GLIAL.values(),[])+['CFL1','CFL2','NPTXR','ATF4','ATF5','HSPA5','HSPD1','HSPA9','CLPP','DDIT4','NPY','ATF3','JUNB','HMOX1','ASNS','MAPT','APP','RPH3A','MBP']))
def ext(x):
 z=useplus(x)
 if set(G+V)<=set(x):
  z['gr']=z[G].mean(axis=1);z['ves']=z[V].mean(axis=1)
  z[BASE]=z.gr-z.ves;z['quita_VGF']=z[G[1:]].mean(axis=1)-z.ves
  z[GR]=z.VGF-z[G[1:]].mean(axis=1)
  z['VGF_SCG2']=z.VGF-z.SCG2
  for k in ['VGF','SCG2','SCG3','SST','GAD2','RPH3A']:z[k+'_ves']=z[k]-z.ves
 for k,v in GLIAL.items():
  if set(v)<=set(x):z[k]=x[v].mean(axis=1)
 return z
def spatial():
 x,u,y,g=files();s=scales(x,u,y)
 out=[];qc=[];ad=[];ag=[]
 v0=y.columns.intersection(KEEP)
 for norm,v in s.items():
  r=ext(v[v0])
  for a,b in [('tangle','far'),('plaque','far'),('tangle','plaque'),('tangle','close'),('close','far'),('plaque','close'),('far','ctrl'),('tangle','ctrl'),('plaque','ctrl')]:
   if b=='ctrl'and norm not in ['mediana','pre']:continue
   p=take(u,r,a);q=take(u,r,b)
   if b!='ctrl':assert p.index.equals(q.index)
   t=cmp(p,q,b!='ctrl')
   raw=take(u,y[v0],a);raw2=take(u,y[v0],b)
   if norm=='mediana':
    for k in v0:qc.append(dict(a=a,b=b,gen=k,n=len(raw),m=len(raw2),min1=raw[k].min(),min2=raw2[k].min(),med1=raw[k].median(),med2=raw2[k].median(),pos1=(raw[k]>0).sum(),pos2=(raw2[k]>0).sum()))
    if b!='ctrl':
     h=p-q
     z=u[u.area.eq(a)].set_index('idp').loc[h.index]
     assert len(z)==10
     for g in PAIR+[GR,BASE]:
      for k in ['micro','astro','exc','neuro','oligo','MAPT','APP','ves']:
       if k not in h:continue
       d=h[[g,k]].copy()
       d['const']=1.
       match=stats.pearsonr(d[g],d[k])
       # Intersección cuando no hay cambio del marcador acompañante.
       ux=d[k].to_numpy(float);yy=d[g].to_numpy(float);J=np.c_[np.ones(len(h)),ux]
       slope=np.linalg.lstsq(J,yy,rcond=None)[0]
       ag.append(dict(a=a,ref=b,senal=g,ajuste=k,r=match.statistic,p=match.pvalue,cero=slope[0],x0=ux.min(),x1=ux.max(),cambio=h[g].mean(),extrapola=(ux.min()*ux.max()>0)))
     for label,idx in [('e4',z['apoe status'].str.contains('4')),('44',z['apoe status'].eq('44'))]:
      ctrl=cmp(h.loc[idx],h.loc[~idx],False)
      ad.append(ctrl.assign(a=a,ref=b,comparacion=label))
   out.append(t.assign(a=a,ref=b,escala=norm))
 d=pd.concat(out,ignore_index=True);d['q_pantalla']=bh(d.p)
 x0=d.escala.eq('mediana')
 sel=x0&d.senal.isin(PAIR)&((d.a.eq('plaque')&d.ref.eq('far'))|(d.a.eq('tangle')&d.ref.isin(['plaque','close'])))
 assert sel.sum()==9
 d.loc[sel,'holm9']=holm(d[sel].p)
 for v in ['cpm','pre','neuronas']:
  g=d[d.escala.eq(v)&d.senal.isin(PAIR+[GR,BASE])]
  m=g.merge(d[x0],on=['a','ref','senal'])
  assert np.allclose(m.b_x,m.b_y)
 save(d,'r6_pares_stg');save(qc,'r6_pares_stg_cobertura');save(ag,'r6_pares_stg_glia')
 a=pd.concat(ad,ignore_index=True);a['q_all']=bh(a.p);save(a,'r6_pares_stg_apoe')
 print(report(d[x0&d.senal.isin(PAIR+[GR,BASE])&((d.a.eq('tangle')&d.ref.ne('ctrl'))|(d.a.eq('plaque')&d.ref.eq('far')))],'senal a ref delta p holm9 pos omite_min omite_max',4),flush=True)
def near():
 t=frontal()
 t=t[t.grupo.isin(['AT8','MAP2'])].copy()
 x=t[t.columns.intersection(KEEP)]
 assert set(G+V+SEEDS)<=set(x)
 for col in ['n','mt','genes']:assert col not in x
 masks={'si':t.si&t.cl.eq(9),'si_oculta':t.si_hide&t.cl_hide.eq(9),'ancha':t.qc&t.cl.eq(9),'sin_mezcla':t.qc&t.cl.eq(9)&t.SLC17A7.gt(0)&(t[['GAD2','GAD1','SLC32A1']]==0).all(axis=1),'otras':t.si&t.cl.between(10,12),'todos':t.qc}
 out=[];audit=[]
 for selection,exclude in [('cinco',SEEDS),('trece',SEEDS+G+V)]:
  t['n_free']=t.n-t[exclude].sum(axis=1);t['g_free']=t.genes-t[exclude].gt(0).sum(axis=1);t['m_free']=t.mt*t.n/t.n_free.clip(lower=1)
  for tag,mask in masks.items():
   for tol in ([.1,0.,.05,.2]if tag in ['si','si_oculta']else [.1,0.]if tag!='todos'else [0.]):
    if selection=='trece'and (tol==0. or tag not in ['si','si_oculta']):continue
    for limit in ([1000,2000] if tol in [0.,.1]else [1000]):
     props=dict(modo=tag,tol=tol,minimo=limit,excluye=selection)
     idx=[];a1=[];b1=[]
     for who,d in t[mask&t.n.ge(limit)].groupby('idp'):
      i,j=edges(d,tol)
      if min(len(i),len(j))<5:continue
      idx.append((len(i),len(j)))
      a1.append(metric(t,x,i,limit));b1.append(metric(t,x,j,limit))
     if len(idx)<3:continue
     props.update(somas_a=sum(v[0]for v in idx),somas_b=sum(v[1]for v in idx))
     audit.append(dict(**props,n=len(idx),minimo_celulas=int(np.min(idx))))
     methods=sorted(set.intersection(*[set(y.index)for y in a1+b1]))
     for method in methods:
      a=pd.DataFrame([s.loc[method]for s in a1]).reset_index(drop=True)
      b=pd.DataFrame([s.loc[method]for s in b1]).reset_index(drop=True)
      det=method.startswith('det_')or method=='deteccion'
      if not det:a=ext(a);b=ext(b)
      r=cmp(a,b,True)
      if det:r['delta']=np.nan
      out.append(r.assign(**props,medida=method))
 d=pd.concat(out,ignore_index=True);d['q']=bh(d.p.fillna(1))
 save(d,'r6_pares_ajuste');save(audit,'r6_pares_ajuste_uso')
 v=d[d.modo.eq('si')&d.excluye.eq('cinco')&d.minimo.eq(1000)&d.tol.isin([.1,0.])&d.medida.eq('cpm')&d.senal.isin(PAIR+SEEDS+[GR,BASE])]
 print(report(v,'senal n tol somas_a somas_b delta p pos',5))
if __name__=='__main__':spatial();near()
