from sea_mito_extrae import *
from sea_matriz import massfit
from functools import lru_cache
E4=['L23-IT','L4-IT','L5-IT','L6-IT']
I4=['Sst','Pvalb','Lamp5','Vip']
PAIRS={'E4':E4,'I4':I4,'EI8':E4+I4}
FIVE0=['BCKDHB','BDH1','DBT','MRPL47','FASN']
ELEVEN=['MIGA1','NOCT','AFG1L','ATP5MK','FDX2','DMAC2L','MAIP1','TIMM29','MRPL58','MMUT','ATP5PF']
OTHER='NRN1 VGF SCG2 GRHPR PAFAH1B3 SARM1 NAMPT NMNAT2 ATAD1 ATP8A1 TMEM30A NDUFS8 EEF1A2 SYP SNAP25 DLG4 MAP2'.split()
@lru_cache(None)
def panels():
 selected=tab('cv_pesos').query("variante=='nueva' and cobertura=='comun' and area=='BA37' and grupo!='IF'")
 fix={k:set(selected.loc[selected.grupo==k,'gen'].to_list()) for k in ROMA}
 assert list(map(len,fix.values()))==[33,2,8,10,10]
 em=tab('sea_mito_nombres')
 measured=set(em.gen[em.salvado])
 subset=em.loc[em.mito&em.salvado]
 raw={k:set(complexes()[k])&measured-{'ATP5IF1'} for k in ROMA}
 assert (set(FIVE0+ELEVEN)|set(selected.gen))<=measured
 groups={'fija':fix,'total':raw}
 for key in ['fija','total']:
  groups[key+'_nuc']={k:{g for g in v if not g.startswith('MT-')} for k,v in groups[key].items()}
 return groups,set(subset.gen),measured
def readraw(stem):
 nm=where(stem);v=idxblock(stem)
 with np.load(nm,allow_pickle=False) as t:
  assert np.array_equal(t['tot'],v.suma_X) and DESC.loc['pseudobulk/'+stem+'.h5ad'].sha256==t['source'].item()
  m=pd.DataFrame(t['m'],columns=t['labs'])
  for i,s in enumerate(QS):v[s]=t['qc'][:,i]
 assert v.index.equals(m.index)
 return v,m
def grouped(v,m):
 for reg,method in USES:
  ok=(v['Brain Region']==reg)&v.method.eq(method)&~v.experiment_component_failed
  s=v.loc[ok]
  q=s.groupby('id')[['n','suma_X']].sum();q=q[q.n.ge(50)]
  if len(q)<12:continue
  t=m.loc[ok].groupby(s.id).sum().loc[q.index].astype(float)
  q['prof']=np.log(q.suma_X/q.n)
  q['ln']=np.log(q.n)
  q['logtotal']=np.log(q.suma_X)
  h=list(QS)+['RIN']
  num=s[h].mul(s.n,axis=0).groupby(s.id).sum()
  den=s[h].notna().mul(s.n,axis=0).groupby(s.id).sum()
  q=q.join((num/den).rename(columns={'RIN':'rinlocal'}))
  q['balance']=np.log(q.intron/q.exon)
  for tag in ['AT8','NeuN','placas','nAT8']:q[tag]=clin()[tag+'_'+reg] if tag+'_'+reg in clin() else np.nan
  yield reg,method,q,t
def panel_index(m,q,z=None,thin=False):
 sets,mit,measured=panels()
 assert m.index.equals(q.index) and (m>=0).all().all()
 # log2(count + 0.5) on original aggregated scale, then subtract log2(total/10^6).
 # log-ratios cancel the library constant exactly.
 lib=q.suma_X/1.e6
 cpm=m.div(lib,axis=0)
 log=np.log2(m+.5).sub(np.log2(lib),axis=0) if z is None else z
 def mean(t,g):
  assert len(g)>0
  return t[sorted(g)].mean(axis=1)
 signals={};desc=[]
 def put(s,a,b=(),x=log):
  if not len(a):return
  u=mean(x,a)
  if len(b):
   assert not set(a)&set(b)
   u=u-mean(x,b)
  signals[s]=u
  if thin:return
  coords=sorted(set(a)|set(b))
  med=m[coords].median(axis=0)
  desc.append(dict(senal=s,num=len(a),den=len(b),n=len(m),min_mediana=med.min(),mediana=med.median(),cero_frac=(m[coords]==0).values.mean(),med_menor5=int((med<5).sum())))
 aux={}
 for k,p in sets.items():
  A=set.union(*(p[h] for h in ROMA[:-1]));B=p['V']
  put(k,A,B);aux[k]=(A,B)
 if not thin:
  A,B=aux['fija']
  common=sets['fija']
  nuc={g for g in mit if not g.startswith('MT-')}
  rest=nuc-A-B-set(FIVE0+ELEVEN+OTHER)
  put('cadena',A,rest);put('atp',B,rest)
  put('nuc_I_IV',aux['fija_nuc'][0],rest);put('ADN_mt',mit-nuc,rest)
  put('protones',common['I']|common['III']|common['IV'],common['II']|common['V'])
  for h in ROMA[:-1]:put('sin_'+h,A-common[h],B)
  put('cpm05',A,B,np.log2(cpm+.5))
  put('una',A,B,np.log2(m+1))
  put('decima',A,B,np.log2(m+.1))
  for k0,cut in [('med5',5),('med10',10)]:
   sel=set(m.columns[m.median()>=cut])
   if min(len(A&sel),len(B&sel))>=3:put(k0,A&sel,B&sel)
  for key,(a,b) in aux.items():
   signals['suma_'+key]=np.log2((m[sorted(a)].sum(axis=1)+.5)/len(a))-np.log2((m[sorted(b)].sum(axis=1)+.5)/len(b))
  for s in ELEVEN+FIVE0+[g for g in OTHER if g in m]:
   put('gen_'+s,[s])
   put('rel_'+s,[s],rest)
  for key,ids in [('pre','SYP SNAP25 STXBP1 SYN1 SYN2 SYT1'),('post','DLG4 HOMER1 CAMK2A GRIA1 GRIA2 GRIN1 DLG2 SHANK1 SHANK2 SHANK3'),('respuesta','ARC NPAS4 EGR1 FOS FOSB JUNB'),('identidad','RBFOX3 MAP2 NEFH NEFL'),('glucolisis','ENO1 ENO2 GAPDH LDHA LDHB HEXA ALDOA ALDOC PGK1 GPI PFKP HK1 HK2 TPI1 PGAM1 PKM')]:
   g=[i for i in ids.split() if i in m]
   put(key,g)
  for a,b in [('VGF','SCG2'),('DBT','PAFAH1B3'),('NDUFS8','GRHPR')]:put(a+'_'+b,[a],[b])
 put('cinco',FIVE0[:4],[FIVE0[-1]])
 put('once',ELEVEN,{g for g in mit-set(ELEVEN) if not g.startswith('MT-')})
 y=pd.DataFrame(signals,index=q.index)
 assert np.isfinite(y.values).all()
 return y,desc
def aggregate(H,needed=None):
 # Class-specific offset removed before equal-weight aggregation within a donor.
 if needed is None:needed=3 if len(H)==4 else 6
 x=[];y=[]
 for q,t in H:
  x.append(q);y.append(t-t.mean())
 a=pd.concat(x);b=pd.concat(y)
 n=a.groupby(level=0).size()
 u=n.index[n>=needed]
 z=a.groupby(level=0).mean().loc[u]
 v=b.groupby(level=0).mean().loc[u]
 # Drop coverage-dependent extra panels for which too few classes are measured.
 cnt=b.notna().groupby(level=0).sum().loc[u]
 v=v.loc[:,cnt.eq(n.loc[u],axis=0).all()]
 z['nclasses']=n.loc[u]
 return z,v
def diffpair(a,b):
 q,y=a;p,x=b
 common=q.index.intersection(p.index);g=y.columns.intersection(x.columns)
 v=q.loc[common]-p.loc[common]
 return v,y.loc[common,g]-x.loc[common,g]
def compose(table,groups=True):
 t=dict(table)
 if groups:
  for coord in USES:
   for label,classes in PAIRS.items():
    group=[table[g,coord[0],coord[1]] for g in classes if (g,coord[0],coord[1]) in table]
    if len(group)>=3:t[label,*coord]=aggregate(group,3 if label!='EI8' else 6)
 for k in set([h[0] for h in t]):
  for a,b,tech in [('MTG','DFC',V3),('ITG','STG',HT),('MTG','DFC',MULTI),('ITG','V1C',HT)]:
   if (k,a,tech) in t and (k,b,tech) in t:t[k,a+'-'+b,tech]=diffpair(t[k,a,tech],t[k,b,tech])
 return t
def tests(u,key,main=False):
 d=u
 delta='-' in key
 mem=d.loc[d.con_mri]
 inside=RATIO if 'ITG' in key else ANAT
 a=['placas','prof'] if delta else ['placas','edad','mujer','prof']
 tasks=[('memoria',mem,'principal',inside),('AT8',d,'local',a)]
 if main:
  tasks.extend([('memoria',mem,'simple',BASE_SEA),('memoria',mem,'prof',inside+['prof','ln']),('memoria',mem,'otros',inside+COP_SEA),
   ('memoria',mem,'calidad',inside+['balance','prof','ln']),('memoria',mem,'histologia',inside+['placas','AT8','NeuN']),
   ('memoria',mem,'anat',ANAT if inside==RATIO else RATIO),('AT8',d,'dense',a+['NeuN']),('AT8',d,'anatomia',a+['derecho','rel_itg','NeuN']),
   ('AT8',d,'calidad',a+['balance','ln','NeuN']),('AT8',d,'carga',a+['braak','cerad','NeuN'])])
  if 'ADN_mt' in u:
   tasks.extend([('memoria',mem,'sin_mt',inside+['ADN_mt','prof']),('AT8',d,'sin_mt',a+['ADN_mt','balance'])])
  if 'nclasses' in u and u.nclasses.nunique()>1:
   tasks.extend([('memoria',mem,'nclases',inside+['nclasses']),('AT8',d,'nclases',a+['nclasses'])])
 return tasks
def fit_panel(t,small=False):
 pieces=[]
 for (cl,key,tech),(q,v) in t.items():
  if len(q)<16:continue
  d=join0(q.join(v))
  for target,h,how,cc in tests(d,key,cl in PAIRS):
   if small and how not in ['principal','local','calidad']:continue
   features=[k for k in v if k not in cc]
   if how not in ['principal','local']:
    features=[k for k in features if k in ['fija','total','fija_nuc','total_nuc','cadena','atp','cinco','once','gen_NOCT','rel_MIGA1','rel_MMUT','rel_AFG1L','suma_fija','cpm05','suma_fija_nuc']]
   if not features:continue
   r=massfit(h,features,target,cc,invert=True)
   if len(r):pieces.append(r.assign(clase=cl,region=key,tecnica=tech,rasgo=target,modelo=how))
 return pd.concat(pieces,ignore_index=True)
def leading(r):
 common=r.clase.isin(['E4','I4'])&r.senal.eq('fija')
 m1=common&r.region.isin(['MTG','DFC'])&r.tecnica.eq(V3)&r.rasgo.eq('memoria')&r.modelo.eq('principal')
 m2=common&r.region.isin(['ITG','ITG-STG'])&r.tecnica.eq(HT)&r.rasgo.eq('AT8')&r.modelo.eq('local')
 return m1,m2
def run0():
 table={};cs=[];cover=[]
 for k in tab('sea_integridad').archivo:
  stem=k.split('.')[0];v,m=readraw(stem)
  for a,b,q,t in grouped(v,m):
   if stem in CLASSES:
    ref,rm=row_e(stem,a,b)
    lo=t.columns.intersection(rm.columns)
    assert q.index.equals(ref.index.sort_values()) or set(q.index)==set(ref.index)
    assert np.array_equal(t[lo],rm.loc[t.index,lo])
   y,desc=panel_index(t,q)
   table[stem,a,b]=q,y
   cs.extend(dict(clase=stem,region=a,tecnica=b,**row) for row in desc)
   cover.append(dict(clase=stem,region=a,tecnica=b,personas=len(q),nucleos=q.n.sum(),mediana=q.n.median(),n_act=int(join0(q).con_mri.sum())))
  print(stem,len(table),flush=True)
 save(cs,'sea_mito_cuentas');save(cover,'sea_mito_muestras')
 u=compose(table)
 r=fit_panel(u)
 m1,m2=leading(r)
 for nm,p in [('memoria',m1),('local',m2)]:
  assert p.sum()<=4
  if p.any():r.loc[p,'holm4']=holm(list(r.loc[p,'p'])+[1]*(4-p.sum()))[:p.sum()]
 r['q']=bh(r.p.fillna(1))
 save(r,'sea_mito_asociaciones')
 print(report(r[m1|m2],'clase region tecnica rasgo n r p r_rangos p_rangos holm4 mejora',4))
 print(report(r[r.senal.isin(['fija','fija_nuc','cinco','once'])].nsmallest(6,'p'),'clase region rasgo modelo senal n r p q',6))
if __name__=='__main__':run0()
