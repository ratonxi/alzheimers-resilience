from r6_prot import *
import r6_prot as rp
from r6_granulos import G,V,BASE,G0,PAIR,CARGO,GENES,SEEDS,useplus
from razon_trayectoria import dataw
import os,json
GP=list(dict.fromkeys(G+V+G0+CARGO+'SST RPH3A RAB3A CHGA CHGB SCG5 NRXN3 NRXN2 NRXN1 CFL1 CFL2 SLC32A1 GAD1 GAD2 GRIN2A DLG4 HES4 MID1IP1'.split()))
CORE=[BASE,'gr','ves','quita_VGF','otras_ves','RPH3A_pre']+PAIR
RP=['banner','rosmap','BA37','SMTG','P2_3_alta']
def prep(z):
 x=z[z.columns.intersection(GP)]
 assert x.columns.is_unique and np.isfinite(x.values).all()
 u=useplus(x)
 if set(G)<=set(x):u['gr']=x[G].mean(axis=1)
 if set(V)<=set(x):
  b=x[V].mean(axis=1);u['ves']=b
  if set(G)<=set(x):u[BASE]=u.gr-b
  if set(G[1:])<=set(x):u['quita_VGF']=x[G[1:]].mean(axis=1)-b
  for k in G+['SST','GAD1','GAD2','SLC32A1','SCG5','CHGA','CHGB','RPH3A','RAB3A','NPTXR','CAP2','DDIT3','LONP1','FBXW7','NRXN3','GRIN2A','VAMP2','SV2A','NPTX2','NRN1']:
   if k in x:u[k+'_ves']=x[k]-b
  for k,l in [('otras',['CHGA','CHGB','SCG5']),('procesa',['CPE','PAM','PCSK1','PCSK2','PCSK1N']),('ves2',['STX1A','STX1B','SV2A','SYN2','VAMP2','RAB3A'])]:
   if set(l)<=set(x):
    v=x[l].mean(axis=1);u[k+'_ves']=v-b
    if 'gr'in u:u['gr_'+k]=u.gr-v
 h=[k for k in ['SYP','RAB3A','SYT1','STXBP1','SNAP25']if k in x]
 if len(h)==5:
  if 'RPH3A'in x:u['RPH3A_pre']=x.RPH3A-x[h].mean(axis=1)
  if 'gr'in u:u['gr_pre']=u.gr-x[h].mean(axis=1)
 for k in ['RPH3A','NRXN3','CAP2','FBXW7']:
  for j in ['RAB3A','SYP','SNAP25','SYT1','GRIN2A','DLG4','CFL1','CFL2','NPTX2','NRN1']:
   if k in x and j in x:u[k+'_'+j]=x[k]-x[j]
 f=features(z)
 for s in ['pre6','post6']:
  if s in f:u[s]=f[s]
 return u
def audit():
 rows=[];cov=[];pl=[];pl2=[]
 rp.TARGET=CORE+['SLC32A1','GAD2','SCG2','SCG3','RPH3A','otras_ves']
 def cover(k,z):
  w=prep(z)
  for g in GP+CORE:cov.append(dict(area=k,gen=g,presente=g in w,n=len(z)))
  print(k,len(z),set(G+V)-set(w),[g for g in CORE if g in w],flush=True)
  return w
 for k in ALL_H:
  d,c,z,t,f=prim(k)
  w=cover(k,z);lot=k not in UW
  for lab in ['local','cel_sin','celula','sinapsis','amplio','externo','externo_pre']:
   if lab in c:rows+=one(d,w,c[lab],k,lab,lot=lot,perm=lab=='cel_sin'and k in RP)
 for num in [3,5]:
  d,z=syn_data(num)
  w=cover('P2_'+str(num),z)
  cc=[g for g in P2_C if g!='alta']
  mods={'basico':cc,'pre':cc+['an_pre6'],'pre_post':cc+['an_pre6','an_post6'],'lesiones':cc+['lewy','tdp','macro','micro']}
  for gr in ['alta','baja','total','int','dentro']:
   k='P2_'+str(num)+'_'+gr
   u=d[d.alta==1] if gr=='alta' else d[d.alta==0] if gr=='baja' else d
   extra={'alta':[],'baja':[],'total':['alta'],'int':['libre','alta'],'dentro':['dx']}[gr]
   for tag,a in mods.items():
    for tar in ['int'] if gr=='int' else ['cog'] if gr=='dentro' else ['cog','libre']:
     rows+=one(u,w,extra+a,k,tag,tar=tar,perm=k in RP and tag=='basico'and tar=='libre')
 a=pd.DataFrame(rows)
 sel=a.variable.eq('libre')&((a.area.isin(RP[:-1])&a.modelo.eq('cel_sin'))|(a.area.eq(RP[-1])&a.modelo.eq('basico')))
 for names,label in [([BASE],'holm5'),(PAIR,'holm15')]:
  use=sel&a.senal.isin(names)
  for f in ['p','p_perm']:
   a.loc[use,label+'_'+f]=holm(np.r_[a.loc[use,f].fillna(1.),np.ones(len(RP)*len(names)-use.sum())])[:use.sum()]
 a['q_global']=bh(a.p.fillna(1.));save(a,'r6_gran_prot')
 old=tab('r6_rsrp_prot')
 dims=['area','modelo','senal','variable']
 t=old.merge(a,on=dims,validate='1:1')
 assert np.allclose(t.p_x,t.p_y,equal_nan=True)
 print(report(a[sel&a.senal.isin(CORE)],'area senal n cambio cambio_li cambio_ls r p p_perm holm5_p',5),flush=True)
 for year in [2026,2025]:
  d,x,y=read_case(year)
  X=cover('placa_'+str(year),x);Y=prep(y)
  u=X-Y.loc[X.index]
  for key in u:
   t=u[key]
   pl.append(dict(serie=year,senal=key,**tp(t.to_numpy()),p_wil=stats.wilcoxon(t).pvalue))
  gr=['MCI','AD'] if year==2026 else ['Control','LOAD']
  cases=d[d.dx.isin(gr)].copy();cases['libre']=cases.dx.eq(gr[0]).astype(float)
  xx={'vecina':Y}
  if year==2026:xx.update(placa=X,media=(X+Y.loc[X.index])/2,region=u)
  for label,a in xx.items():
   cc={'sin':[]}
   if year==2026:cc.update(edad=CORE0,tau=CORE0+['braak'],lesiones=CORE0+['braak','cerad','educ','lewy','tdp','arteriolas','macro','micro'])
   for lab,c in cc.items():
    for v in fac(cases,a,c,lot=False):pl2.append(dict(serie=year,material=label,modelo=lab,**v))
 for name,data in [('placa',pl),('estadio',pl2)]:
  a=pd.DataFrame(data);a['q_all']=bh(a.p.fillna(1));save(a,'r6_gran_prot_'+name)
 save(cov,'r6_gran_prot_cobertura')
 blsa()
def blsa():
 v=dataw();v=v[v.gen.isin(GP)].copy()
 canonical={'VGF':'O15240','SCG2':'P13521','SCG3':'Q8WXD2','SNAP25':'P60880','SYP':'P08247','SYN1':'P17600','SYT1':'P21579','STXBP1':'P61764'}
 v['principal']=v.proteina.str.split('|',regex=False).str[-1].eq(v.gen.map(canonical))
 mm=v.gen.isin(G+V)&v.modelo.eq(5)
 v.loc[mm,'holm_todas']=holm(v.loc[mm,'p'].fillna(1.))
 s=mm&v.principal
 assert not v[s].duplicated(['gen','cohorte']).any()
 v.loc[s,'holm16']=holm(np.r_[v.loc[s,'p'].fillna(1),np.ones(16-s.sum())])[:s.sum()]
 save(v,'r6_gran_prot_blsa')
if __name__=='__main__':audit()
