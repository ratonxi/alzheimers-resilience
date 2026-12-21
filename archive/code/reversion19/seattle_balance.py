from sea_extreg import *
from razon_composicion import FOCUS,SUP,names_annot
import itertools
PRIMARY=['DBT/PAFAH1B3','PRKCG/S100B','NDUFS8/GRHPR']
TARGETS=list(dict.fromkeys(PRIMARY+FOCUS+SUP+['VGF/NRN1','PDHA1/PAFAH1B3','DLAT/PAFAH1B3','DLST/PAFAH1B3','PRKCE/S100B']))
REGS=['MTG','DFC','ITG','STG','V1C']
NL=['L23-IT','L4-IT','L5-IT','L6-IT']
INH=['Vip','Pvalb','Sst','Lamp5']
GLIA=['Astrocyte','Oligodendrocyte','Immune']
GROUPS={'todas':NL+INH+GLIA,'neuronas':NL+INH,'corteza':NL+['Sst','Pvalb']+GLIA,'mixta': ['L23-IT','Pvalb','Sst']+GLIA,'glia':GLIA,'excitadoras':NL,'inhibidoras':INH}
GEN0=list(dict.fromkeys(' '.join(TARGETS).replace('/',' ').split()+list(names_annot())+'BCKDHB BCKDHA DLD BCKDK PPM1K PDK1 PDK2 PDK3 PDK4 MPC1 MPC2 PDHA1 PDHB DLAT PDHX PDP1 PDP2 OGDH DLST DHTKD1 GCSH LIAS LIPT1 LIPT2 FDX1 FDX2 ACO2 FH MDH2 VDAC1 VDAC2 OGDHL MTCH2 NPTX2 SST GFAP PLP1 MAP2 RBFOX3 SLC17A7 GAD1 GAD2 AIF1 SLC1A2 SLC1A3 ALDH1L1 MOBP SYP STXBP1 NRN1 VGF'.split()))
FEATURES=['n','suma_X','prof','ln','balance','gex_cel','AT8','placas','NeuN']
@lru_cache(None)
def variables():
 g=tab('sea_ampliado')
 allg=set(g.loc[g.medido.eq(1),'gen'])
 ok=[x for x in GEN0 if x in allg]
 return ok,[s for s in TARGETS if set(s.split('/')).issubset(ok)]
@lru_cache(None)
def nucleus(stem,reg):
 g,_=variables()
 d,m=row_e(stem,reg)
 return d[FEATURES].copy(),m[g].copy()
def express(cpm,offset=.5,ratios=True):
 z=np.log2(cpm+offset)
 if ratios:
  _,g=variables()
  diff={s:z[s.split('/')[0]]-z[s.split('/')[1]] for s in g}
  z=pd.concat([z,pd.DataFrame(diff,index=z.index)],axis=1)
 return z
def frame(stem,reg,offset=.5):
 d,m=nucleus(stem,reg)
 z=express(m.div(d.suma_X,axis=0)*1.e6,offset)
 return d.join(z),m
def mark(stem,reg,offset=.5):
 d,m=frame(stem,reg,offset)
 if reg in REGION0:
  b,x=frame(stem,REGION0[reg],offset)
  ix=b.index.intersection(d.index)
  a=d.loc[ix]-b.loc[ix]
  a[['n','suma_X']]=np.minimum(d.loc[ix,['n','suma_X']],b.loc[ix,['n','suma_X']])
  r=pd.DataFrame(np.minimum(m.loc[ix],x.loc[ix]),columns=m.columns,index=ix)
  yield reg+'-'+REGION0[reg],join0(a),r
 yield reg,join0(d),m
def one(t,genes,ct,y,adj,metadata):
 d=t.dropna(subset=[y]+adj)
 if not len(d):return None
 z=massfit(d,genes,y,adj,invert=y!='memoria')
 if z.empty:return None
 c=ct.loc[d.index]
 # Genomic features are expected to be nonnegative counts, shared minimum across two regions in a contrast.
 med=c.median()
 zero=c.eq(0)
 names=z.senal.to_list()
 z['mediana_min']=[min(med[v] for v in s.split('/')) for s in names]
 z['algun_cero']=[int(zero[s.split('/')].any(axis=1).sum()) for s in names]
 z['apta']=z.mediana_min.ge(5)
 z['resultado']=y
 z['p_filtrada']=np.where(z.apta,z.p,1.)
 return z.assign(**metadata)
def scenarios(reg,full=False):
 dif='-' in reg
 at=['placas','prof'] if dif else ['edad','mujer','placas','prof']
 adj=RATIO if 'ITG' in reg else ANAT
 out=[('AT8','local',at)]
 if not dif:out+=[('memoria','principal',adj)]
 if not full:return out
 out+=[('AT8','NeuN',at+['NeuN']),('AT8','calidad',at+['balance','gex_cel','ln'])]
 if not dif:out+=[('memoria','otras',adj+COP_SEA),('memoria','tecnico',adj+['prof','ln']),('memoria','histologia',adj+['AT8','NeuN','placas']),('memoria','sin_mri',BASE_SEA),('memoria','alternativa',RATIO if 'ITG' not in reg else ANAT)]
 return out
def run():
 g,p=variables();names=g+p
 print('genes',len(g),'ausentes',set(GEN0)-set(g),len(p))
 out=[];counts=[];single=[];total=[]
 for stem in STEMS:
  print(stem,flush=True)
  for reg in REGS:
   orig,m=nucleus(stem,reg)
   ratio=m.div(orig.suma_X,axis=0)*1.e6
   for name in g:
    x=m[name];c=ratio[name]
    counts.append(dict(clase=stem,region=reg,gen=name,n=len(x),nucleos=int(orig.n.sum()),mediana=x.median(),ceros=x.eq(0).sum(),p25=c.quantile(.25),mediana_cpm=c.median(),p75=c.quantile(.75),media_cpm=c.mean(),media_umi=(x/orig.n).mean()))
   for pseudo in ([.5,.1,2.] if reg in REGION0 else [.5]):
    for area,d,ct in mark(stem,reg,pseudo):
     for y,how,adj in scenarios(area,reg in REGION0 and pseudo==.5):
      sub=d[d.con_mri] if y=='memoria' else d
      fields=names if pseudo==.5 else PRIMARY
      meta=dict(clase=stem,region=area,modelo=how,offset=pseudo)
      z=one(sub,fields,ct,y,adj,meta)
      if z is None:continue
      out.append(z)
      if stem=='L23-IT' and reg in REGION0 and pseudo==.5 and (('-' in area and y=='AT8' and how=='local') or (y=='memoria' and how=='principal')):
       w=z[z.senal.isin(PRIMARY)].copy()
       assert len(w)==3
       assert benchmark(sub.dropna(subset=[y]+adj),adj,w,y=='AT8',y)==2
       single.append(w)
 a=pd.concat(out,ignore_index=True);b=pd.concat(single,ignore_index=True);assert len(b)==12
 b['holm']=holm(b.p_filtrada)
 a['holm_todo']=holm(a.p_filtrada)
 a['q_todo']=bh(a.p_filtrada)
 save(b,'sea_balance_12');save(a,'sea_balance_total');save(counts,'sea_balance_cobertura')
 print(report(b,'region resultado senal n mediana_min algun_cero r r_rangos mejora p holm',4))
 print(len(a),a.apta.sum(),a.q_todo.min())
 print(report(a[a.senal.isin(PRIMARY)].nsmallest(4,'p_filtrada'),'region resultado clase senal modelo n r p_filtrada q_todo',5))
if __name__=='__main__':run()
