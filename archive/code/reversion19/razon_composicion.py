from razon_trayectoria import *
from comparar_pares import *
from ndu_panel import nduids
from vgf_lotes import nested,between,jk
from functools import lru_cache
def names_annot():
 a=panel()|EX|dict(GRIA2='P42262',ACTN1='P12814-3',ATP6V0D1='P61421',ANXA4='P09525',CAP2='P40123',CBR1='P16152',GLO1='Q04760',HNRNPA2B1='P22626',XRCC6='P12956',RPH3A='Q9Y2J0',HP1BP3='Q5SSJ5',PRKCA='P17252',PRKCB='P05771',PDHB='P11177',PDHX='O00330',DLAT='P10515',DLD='P09622',HAGH='Q16775',PGD='P52209-2',ATP5D='P30049',PGAM2='P15259',DLG4='P78352',GNAQ='P50148',NPTXR='O95502')
 del a['GRIA2_canon']
 for s in set(nduids())-{'NDUFS4','NDUFS8'}:a.pop(s,None)
 return a
FOCUS=[a+'/'+b for a,b in PAIRS.values()]
SUP='VGF/ANXA4 CAP2/CBR1 PDHA1/XRCC6 PDHA1/HNRNPR ATP6V0D1/GLO1 GRIA2/GLO1 ACTN1/HNRNPA2B1 PDHA1/HNRNPA2B1 RPH3A/HP1BP3 VGF/SCG2 DBT/PAFAH1B3 TRAPPC3/PAFAH1B3 VGF/PGD VGF/GLO1 ATP5D/PGAM2 DLG4/GLO1 DLG4/GNAQ'.split()
TARGET_NAMES=FOCUS+SUP
REFS=dict(Neuro='P11137 Q13509 P09936 P07196 P12036 P09104 P46821 P13591',Astro='P14136 P55087 O75891 P43004 P43003 P15104 P17302 P09972 Q9Y6R1',Oligo='P02686 P09543 P60201 P20916 Q16653',Micro='P11215 P08575 P02747 P02746 P02745 P55008 Q9NZC2 P25774',Vaso='P04275 P16284 P02462 P11166 P17948 P62736',Mito='P21796 P45880 O96008 P10809 O75390 Q99798 P07954 P40926',Exc='Q9P2U7 Q9UQM7 P42261 P42263',Inh='Q99259 Q05329',Post='Q15700 O14490 Q9ULB1 Q8N2Q7 Q9P2S2',Pre='P17600 Q92777 P21579 P61764 P08247 P63027 Q7L0J3 P60880',CI=' '.join(s for v,s in nduids().items() if v not in ['NDUFS4','NDUFS8']))
# Atomic reference panels avoid use of any of the targeted numerator or denominators.
REFS={k:v.split() for k,v in REFS.items()}
@lru_cache(None)
def allref():
 common=set.intersection(*(set(frames(k)[1].dropna(axis=1)) for k in FR+CHI+UW))
 a={p:[q for q in l if q in common] for p,l in REFS.items()}
 return a
def signals(t,base='comun'):
 refs=allref() if base=='comun' else REFS
 markers=names_annot()
 assert not set(markers.values())&set(q for s in refs.values() for q in s)
 u=pd.DataFrame(index=t.index)
 good=t.columns[t.notna().all()]
 cover=[]
 for s,r in refs.items():
  g=[a for a in r if a in good]
  cover.append(dict(panel=s,n=len(g),marcadores=' '.join(g),tipo=base))
  if len(g)>=2:
   u['c_'+s]=t[g].mean(axis=1)
 for s,q in markers.items():
  if q in good and t[q].std()>1.e-9:u['v_'+s]=t[q]
 for x in TARGET_NAMES:
  i,j=['v_'+a for a in x.split('/')]
  if i in u and j in u:u[x]=u[i]-u[j]
 for group,refs0 in [('PDH','PDHA1 PDHB DLAT DLD PDHX'),('PDH3','PDHA1 PDHB DLAT'),('PKC','PRKCG PRKCE'),('CORE','PRKCE HOMER1 GRIA2')]:
  vals=['v_'+s for s in refs0.split()]
  if set(vals).issubset(u):u['m_'+group]=u[vals].mean(axis=1)
 for k,ref in [('c_Mito','v_PDHA1'),('c_Mito','m_PDH3'),('c_Mito','v_NDUFS8'),('c_Neuro','v_PRKCG'),('c_Astro','v_S100B'),('c_Neuro','v_CAP2'),('c_CI','v_NDUFS8'),('c_Neuro','v_GRIA2'),('c_Post','v_CAP2'),('c_Post','v_PRKCG')]:
  if k in u and ref in u:u[ref+'-'+k]=u[ref]-u[k]
 return u,pd.DataFrame(cover)
def raw(k):
 if k!='BA37-BA6':
  d,t=frames(k)
  return d,t,source(k)
 h=pd.read_parquet(C/('gf_'+k+'.parquet'))
 t=frames('BA37')[1]-frames('BA6')[1]
 assert np.allclose(t[VG],h.VGF)
 return h,t,'Chicago'
def covariates(k,src,u):
 cc=dict(controls(src))
 local=cc['local']
 extended=cc['amplio'] if k not in CHI+['BA37-BA6'] else ['APP17solo','tau354','tau_cor','ab_rel']
 use=[c for c in ['c_Neuro','c_Astro','c_Oligo','c_Micro','c_Vaso'] if c in u]
 syn=[c for c in ['c_Pre','c_Post'] if c in u]
 assert 'c_Neuro' in use and 'c_Astro' in use
 out={'local':local,'amplio':extended,'neurona':local+['c_Neuro'],'astrocito':local+['c_Astro'],'balance':local+['c_Neuro','c_Astro'],'celula':local+use,'sinapsis':local+syn,'mito':local+['c_Mito'],'cel_sin':local+use+syn,'todo':local+use+syn+['c_Mito'],'previo':local+['PRE','NRN1','VGF','SCG2'],'parcial':local+['PRE','NRN1']}
 return out
def models():
 allres=[];notes=[];corr=[]
 for k in FR+CHI+UW+['BA37-BA6']:
  d,t,src=raw(k);lot=k not in UW
  for base in ['comun','propio']:
   u,co=signals(t,base)
   notes.append(co.assign(area=k))
   c0=covariates(k,src,u)
   data=d.join(u)
   for model,feat in c0.items():
    blocked=set(feat)
    if model=='previo':blocked.update(['v_VGF','v_NRN1','v_SCG2'])
    keep=[v for v in u.columns if v not in blocked and not ('-c_' in v and v.split('-')[-1] in blocked)]
    if not keep:continue
    for result in fit_block(data,feat,keep,lot=lot):
     sig=result['senal'];group='primario' if sig in FOCUS else 'segundo' if sig in SUP else 'otros'
     allres.append(dict(area=k,metodo=base,ajuste=model,controles=' '.join(feat),grupo=group,**result))
   # Assess what fraction of residual contrast variability is captured by composition.
   for model in ['local','balance','celula','sinapsis','mito','todo']:
    a,X,acf=cleanfit(data,c0[model],lot=lot)
    M=np.eye(len(a))-X@np.linalg.pinv(X)
    b=a[[m for m in TARGET_NAMES if m in u]]
    r=M@b;md=np.linalg.norm(r,axis=0)
    if model=='local':base_norm=md
    assert len(a)==len(d) and np.all(md<=(1+1.e-8)*base_norm)
    for s,xx in zip(b.columns,1-(md/base_norm)**2):
     corr.append(dict(area=k,metodo=base,ajuste=model,senal=s,varianza=xx,n=len(a)))
 v=pd.DataFrame(allres)
 for (base,model,group),tt in v[~v.area.eq('BA37-BA6')&v.grupo.isin(['primario','segundo'])].groupby(['metodo','ajuste','grupo']):
  target=(len(FOCUS) if group=='primario' else len(SUP))*8
  assert len(tt)<=target
  v.loc[tt.index,'holm']=holm(list(tt.p)+[1.]*(target-len(tt)))[:len(tt)]
 v['holm_panel']=holm(v.p)
 save(pd.concat(notes,ignore_index=True),'comp_panel')
 save(v,'comp_resultado');save(corr,'comp_varianza')
 for s in ['local','balance','cel_sin','todo']:
  h=v.query("ajuste==@s and metodo=='comun' and grupo!='otros' and area!='BA37-BA6'")
  print(s,len(h))
  print(report(h.nsmallest(5,'p'),'area senal n r cambio p holm holm_panel',6))
 print(allref())
if __name__=='__main__':models()
