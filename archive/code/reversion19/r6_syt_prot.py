from r6_prot import *
import r6_prot as rp
FAM='SYTL1 SYTL2 SYTL3 SYTL4 SYTL5 SYT2 STOML2 RAB27A RAB27B RAB3A RAB3B RAB3C RAB3D RAB3IP RAB3GAP1 RPH3A DOC2A DOC2B UNC13A UNC13B STXBP6 RIMS1 RIMS2 RIMS3 SV2B CPLX1 CPLX2 VAMP2 NGFR ELAVL3 RBFOX3 DLG4 ADCY2 SHC3 FAM171B SLC25A29 LGI2 TANC1 LRP8 NPPC CNP NPR1 NPR2 NPR3 EXTL2 FURIN MME KCNJ3 GABBR1 GABBR2 NRXN3 NRXN1 NTRK2'.split()
KEY=['SYTL2','NPPC','SHC3','LGI2','ADCY2','SLC25A29','FAM171B','NRXN3','KCNJ3']
def panel():
 t=tab('r6_pan_cuatro')
 return sorted(set(t[t.q_global.le(.05)].gen)|set(FAM)|set(LIST))
def feat(z):
 y=features(z)
 a=z[[g for g in panel()if g in z and g not in y]].copy()
 u=y.join(a)
 extra={g+'_'+r:u[g]-u[r] for g in KEY if g in u for r in ['pre6','post6','SYP','VGF','SCG2']if r in u}
 return u.join(pd.DataFrame(extra,index=u.index))
def run():
 rp.TARGET=KEY
 seen=[];rows=[]
 def cover(k,z):
  seen.extend([dict(area=k,n=len(z),gen=g,presente=g in z)for g in panel()])
  print(k,len(z),[g for g in KEY if g in z],flush=True)
 for k in ALL_H:
  d,c,z,t,f=prim(k)
  cover(k,z);w=feat(z)
  lot=k not in UW
  for lab in ['local','cel_sin','celula','sinapsis','amplio','externo','externo_pre']:
   if lab in c:rows+=one(d,w,c[lab],k,lab,lot=lot,perm=lab=='cel_sin' and k=='BA37')
 for num in [3,5]:
  d,z=syn_data(num)
  w=feat(z);cover('P2_'+str(num),z)
  cc=[g for g in P2_C if g!='alta']
  mods={'basico':cc,'pre':cc+['an_pre6'],'pre_post':cc+['an_pre6','an_post6'],'lesiones':cc+['lewy','tdp','macro','micro']}
  for gr in ['alta','baja','total','int','dentro']:
   k='P2_'+str(num)+'_'+gr
   u=d[d.alta==1] if gr=='alta' else d[d.alta==0] if gr=='baja' else d
   extra={'alta':[],'baja':[],'total':['alta'],'int':['libre','alta'],'dentro':['dx']}[gr]
   for tag,a in mods.items():
    for tar in ['int'] if gr=='int' else ['cog'] if gr=='dentro' else ['cog','libre']:
     rows+=one(u,w,extra+a,k,tag,tar=tar,perm=num==3 and tag=='basico' and gr=='alta' and tar=='libre')
 for year in [2026,2025]:
  d,x,y=read_case(year)
  X=feat(x);Y=feat(y);cover('placa_'+str(year),x);cover('vecina_'+str(year),y)
  gr=['MCI','AD'] if year==2026 else ['Control','LOAD']
  cases=d[d.dx.isin(gr)].copy();cases['libre']=cases.dx.eq(gr[0]).astype(float)
  xx={'vecina':Y}
  if year==2026:xx.update(placa=X,media=(X+Y.loc[X.index])/2,region=X-Y.loc[X.index])
  for label,a in xx.items():
   cc={'sin':[]}
   if year==2026:cc.update(edad=CORE0,tau=CORE0+['braak'],lesiones=CORE0+['braak','cerad','educ','lewy','tdp','arteriolas','macro','micro'])
   for lab,c in cc.items():
    for v in fac(cases,a,c,lot=False):rows.append(dict(area=label+'_'+str(year),modelo=lab,variable='libre',**v))
 save(seen,'r6_syt_prot_mapa')
 a=pd.DataFrame(rows)
 sel=((a.area=='BA37')&(a.modelo=='cel_sin')|(a.area=='P2_3_alta')&(a.modelo=='basico'))&a.variable.eq('libre')
 crit=sel&a.senal.eq('SYTL2')
 if crit.any():a.loc[crit,'holm2']=holm(np.r_[a.loc[crit,'p'],np.ones(2-crit.sum())])[:crit.sum()]
 a.loc[sel,'qprim']=bh(a.loc[sel,'p'].fillna(1))
 a['q_all']=bh(a.p.fillna(1));save(a,'r6_syt_prot')
 print(report(a[sel&a.senal.isin(KEY)],'area senal n cambio cambio_li cambio_ls r p p_perm qprim',5),flush=True)
if __name__=='__main__':run()
