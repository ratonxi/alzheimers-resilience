from glun_tejido import *
from base import holm,bh
from noct_marco import P2_C
from r6_base import K
TARGET='NPTXR GAD2 SCG3 GAD2_GAD1'.split()
LIST='SST VGF NPTXR GAD2 SCG3 GAD1 NTRK2 GRIA4 NPTX2 NRN1 SCG2 SLC32A1 SYT1 SYP NPTX1 NPY'.split()
def features(z):
 w=z[[g for g in LIST if g in z]].copy()
 pre=[i for i in ['SYP','SNAP25','STXBP1','VAMP2','SV2A','SYN1','SYN2','SYT1'] if i in z]
 if len(pre)>=2:w['pre6']=z[pre].mean(axis=1)
 post=[i for i in ['DLG4','DLG2','GRIN1','HOMER1','SHANK2','GRIA1','GRIA2'] if i in z]
 if len(post)>=2:w['post6']=z[post].mean(axis=1)
 if set(TARGET[:3])<=set(w):w['nuevos']=w[TARGET[:3]].mean(axis=1)
 if {'SST','VGF'}<=set(w):w['dos']=(w.SST+w.VGF)/2
 for y in ['SST','VGF','NPTXR','GAD2','SCG3','SLC32A1','GAD1','NTRK2','NPTX2','nuevos']:
  for r in ['GAD1','VGF','SCG2','pre6','post6','SYP']:
   if y!=r and y in w and r in w:w[y+'_'+r]=w[y]-w[r]
 assert np.isfinite(w.values).all()
 return w
def cache(k,d,w,c,lot):
 import json
 a=K/'prot'/k;a.mkdir(exist_ok=True,parents=True)
 cols=list(dict.fromkeys(sum(c.values(),[])+[g for g in ['lote','libre','cog','dx','alta','int','mmse'] if g in d]))
 d[cols].reset_index(drop=True).to_parquet(a/'cov.parquet',index=False)
 w.loc[d.index].reset_index(drop=True).to_parquet(a/'x.parquet',index=False)
 (a/'info.json').write_text(json.dumps({'control':c,'lot':lot}),encoding='utf8')
def one(dx,w,ad,k,lab,lot=True,tar='libre',perm=False):
 v=dx.copy()
 for g in ['pre6','post6','VGF','SST','GAD1','SCG2','NPTX2','NRN1','nuevos']:
  if g in w:v['an_'+g]=w[g]
 use=w.drop(columns=[g[3:] for g in ad if g.startswith('an_')],errors='ignore')
 out=fac(v,use,ad,lot=lot,tar=tar)
 if not out:return []
 raw=cleanfit(v,ad,key=tar,lot=lot)
 d,Z,_=raw
 y=d[tar].values
 groups=d.groupby('lote').indices if lot else {}
 if k=='P2_3_total' and 'alta' in ad:groups=d.groupby(['lote','alta']).indices
 for a in out:
  a.update(area=k,modelo=lab,variable=tar,controles='+'.join(ad))
  if perm and a['senal'] in TARGET+['VGF','SST','nuevos']:
   a.update(permute(w.loc[d.index,a['senal']].to_numpy(float),y,Z,groups if lot else None,228211,19999))
 return out
def tissue():
 rows=[];cols=[]
 for k in ALL_H:
  d,c,z,t,f=prim(k)
  w=features(z)
  lot=k not in UW
  for g in LIST:cols.append(dict(area=k,n=len(z),gen=g,presente=g in w))
  mods={i:c[i] for i in ['local','cel_sin','celula','sinapsis','amplio','amplia_cs','mediana_global','externo','externo_pre','relacion'] if i in c}
  cache(k,d,w,mods,lot)
  for lab in ['VGF','SST','nuevos','SCG2','NPTX2']:
   if lab in w:mods['mas_'+lab]=c['cel_sin']+['an_'+lab]
  for lab,cc in mods.items():
   rows+=one(d,w,cc,k,lab,lot=lot,perm=lab=='cel_sin' and k in ['BA37','SMTG','banner','rosmap'])
  print(k,len(z),len(rows),flush=True)
 for num in [3,5]:
  d,z=syn_data(num)
  w=features(z)
  cc=[g for g in P2_C if g!='alta']
  for g in LIST:cols.append(dict(area='P2_'+str(num),n=len(z),gen=g,presente=g in w))
  mods={'basico':cc,'pre':cc+['an_pre6'],'pre_post':cc+['an_pre6','an_post6'],'lesiones':cc+['lewy','tdp','macro','micro']}
  for lab in ['VGF','nuevos','SCG2','NPTX2']:
   if lab in w:mods['mas_'+lab]=cc+['an_'+lab]
  cache('P2_'+str(num),d,w,{'basico':cc,'lesiones':mods['lesiones']},True)
  for gr in ['alta','baja','total','int','dentro']:
   k='P2_'+str(num)+'_'+gr
   u=d[d.alta==1] if gr=='alta' else d[d.alta==0] if gr=='baja' else d
   extra={'alta':[],'baja':[],'total':['alta'],'int':['libre','alta'],'dentro':['dx']}[gr]
   for tag,a in mods.items():
    for tar in ['int'] if gr=='int' else ['cog'] if gr=='dentro' else ['cog','libre']:
     rows+=one(u,w,extra+a,k,tag,tar=tar,perm=num==3 and tag=='basico' and gr=='alta' and tar=='libre')
   print(k,len(rows),flush=True)
 save(cols,'r6_prot_mapa')
 a=pd.DataFrame(rows)
 sel=((a.area=='BA37')&(a.modelo=='cel_sin')|(a.area=='P2_3_alta')&(a.modelo=='basico'))&a.senal.isin(TARGET)&a.variable.eq('libre')
 assert sel.sum()==8
 for nm in ['p','p_rango','p_perm']:a.loc[sel,'holm8_'+nm]=holm(a.loc[sel,nm])
 a['q_all']=bh(a.p.fillna(1))
 save(a,'r6_prot')
 print(report(a[sel],'area senal n cambio cambio_li cambio_ls r p p_perm holm8_p holm8_p_perm',6),flush=True)
def plaques():
 rows=[];local=[]
 for year in [2026,2025]:
  d,x,y=read_case(year)
  X=features(x);Y=features(y)
  u=X-Y.loc[X.index]
  for key in u:
   t=u[key]
   local.append(dict(serie=year,senal=key,**tp(t.to_numpy()),p_wil=stats.wilcoxon(t).pvalue))
  gr=['MCI','AD'] if year==2026 else ['Control','LOAD']
  cases=d[d.dx.isin(gr)].copy();cases['libre']=cases.dx.eq(gr[0]).astype(float)
  xx={'vecina':Y}
  if year==2026:xx.update(placa=X,media=(X+Y.loc[X.index])/2,region=u)
  for label,a in xx.items():
   cc={'sin':[]}
   if year==2026:cc.update(edad=CORE0,tau=CORE0+['braak'],lesiones=CORE0+['braak','cerad','educ','lewy','tdp','arteriolas','macro','micro'])
   for lab,c in cc.items():
    for v in fac(cases,a,c,lot=False):rows.append(dict(serie=year,material=label,modelo=lab,**v))
 for name,data in [('placa',local),('estadio',rows)]:
  a=pd.DataFrame(data);a['q_all']=bh(a.p.fillna(1));save(a,'r6_prot_'+name)
if __name__=='__main__':tissue();plaques()
