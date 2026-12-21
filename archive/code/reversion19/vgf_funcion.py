from transferir import *
from paas_cognicion import carlyle,car,car_models,check_lot,csc
TARGETS={'VGF':'O15240','SCG2':'P13521','SCG3':'Q8WXD2','SCG5':'P05408','CHGB':'P05060','CHGA':'P10645','NPTXR':'O95502','NPTX1':'Q15818','NPTX2':'P47972','PTPRN':'Q16849','CPE':'P16870','PCSK1N':'Q9UHG2','PCSK2':'P16519','SST':'P61278','NRN1':'Q9NPD7','RPH3A':'Q9Y2J0','TOLLIP':'Q9H0E2','RAB4A':'P20338','KIF1A':'Q12756'}
T3=['SCG2','CHGB','SCG5']
T5=T3+['CHGA','SCG3']
def raw_frames():
 deep,x,u=get_complete()
 for co,t in deep.groupby('estudio'):
  t=mix(t[t.dx.ne('Control')])
  y=x.loc[t.index].copy()
  y.columns=u.loc[y.columns].uniprot
  assert y.columns.is_unique
  yield 'Johnson',co,t,y,u.set_index('uniprot').gen,True
 for src,name,frame,z,lab,lot in sources():
  f=mix(frame) if lot else frame
  yield src,name,f,z.loc[f.index],lab,lot
def choose(x,lab,src,k):
 d=pd.DataFrame(index=x.index);l=[]
 ids=pd.Series(x.columns,index=x.columns,dtype=str)
 rev=ids.str.split('-').str[0]
 genes=lab.reindex(ids.index)
 for g,un in TARGETS.items():
  alias=rev.eq(un)|genes.eq(g)
  complete=x.notna().all()
  exact=alias&ids.eq(un)
  prefer=(exact&complete) if (exact&complete).any() else alias&complete
  if not prefer.any():prefer=exact if exact.any() else alias
  kk=x.columns[prefer]
  good=(x.loc[:,kk].notna().all(axis=1).sum() if len(kk) else 0)
  l.append(dict(fuente=src,area=k,gen=g,ref=un,opciones=alias.sum(),completas=(alias&complete).sum(),usadas=' '.join(kk),n=good,total=len(x)))
  if len(kk):
   d[g]=x.loc[:,kk].mean(axis=1,skipna=False)
 return d,l
def augment(w):
 w=w.copy()
 if 'VGF' not in w:return w
 if set(T3)<=set(w):w['G3']=w[T3].mean(axis=1,skipna=False)
 if set(T5)<=set(w):w['G5']=w[T5].mean(axis=1,skipna=False)
 for key in T5+['G3','G5','NPTXR','NPTX1','PTPRN','RPH3A','PRE','NRN1','liberacion','SST']:
  if key in w:w['vg_'+key]=w.VGF-w[key]
 if 'NPTXR' in w:
  for key in ['NPTX1','NPTX2','G3','SCG2','PRE','NRN1']:
   if key in w:w['np_'+key]=w.NPTXR-w[key]
 return w
def create():
 cv=[]
 old={k:t for _,k,t,_ in cached()}
 for src,k,t,x,lab,lot in raw_frames():
  z,l=choose(x,lab,src,k)
  cv+=l
  prev=old[k].copy()
  z=z.reset_index(drop=True)
  for tag in ['libre','NRN1','PRE']:
   if tag in t:assert np.allclose(t[tag].values,prev[tag].values,equal_nan=True)
  for tag in prev.columns.intersection(z.columns):
   assert np.allclose(prev[tag],z[tag],equal_nan=True),(src,k,tag)
  w=pd.concat([prev,z.drop(columns=prev.columns.intersection(z.columns))],axis=1)
  w=augment(w)
  w.to_parquet(C/('gf_'+k+'.parquet'))
  print(src,k,len(w),{j:w[j].count() if j in w else 0 for j in ['VGF','SCG2','NPTXR','G3','G5','RPH3A','SST']},flush=True)
 save(cv,'vgf_funcion_mapa')
def small():
 for src,k,_,lot in cached():yield src,k,pd.read_parquet(C/('gf_'+k+'.parquet')),lot
def tests():
 rows=[]
 for src,k,t,lot in small():
  keys=[s for s in list(TARGETS)+['G3','G5','PRE','liberacion','R_NRN1']+list(t.filter(regex='^(vg|np)_')) if s in t]
  for name,cc in controls(src):
   for j,adj in [('sola',[]),('aj_PRE',['PRE']),('aj_SC',['SCG2']),('aj_G3',['G3']),('aj_PRE_NR',['PRE','NRN1']),('aj_pre_sc',['PRE','SCG2']),('aj_tres',['PRE','SCG2','NRN1'])]:
    if not set(adj)<=set(t):continue
    scores=keys if j=='sola' else [u for u in ['VGF','NPTXR','SCG2','vg_SCG2','vg_G3','vg_G5','np_NPTX1','NRN1'] if u in t and u not in adj and (not (u.startswith('vg_') and u[3:] in adj))]
    if not scores:continue
    by={}
    for s in scores:
     ix=tuple(t.index[t[s].notna()].tolist())
     if len(ix)<12:continue
     by.setdefault(ix,[]).append(s)
    for indices,ls in by.items():
     z=t.loc[list(indices)]
     if z.libre.nunique()<2 or len(z.dropna(subset=cc+adj))<13:continue
     try:
      fits=fit_block(z,cc+adj,ls,lot=lot)
     except (AssertionError,ValueError) as e:
      raise RuntimeError((src,k,name,j,str(e))) from e
     for r in fits:
      rows.append(dict(fuente=src,area=k,modelo=name,modo=j,**r))
 g=pd.DataFrame(rows)
 p=g[g.area.ne('BA37-BA6')&g.senal.eq('vg_SCG2')&g.modelo.eq('local')&g.modo.eq('sola')].copy()
 assert 0<len(p)<=8
 p['holm']=holm(list(p.p)+[1]*(8-len(p)))[:len(p)]
 save(g,'vgf_funcion');save(p,'vgf_funcion_principal')
 print(report(p,'area senal n n1 cambio cambio_li cambio_ls r p holm',5))
 print(g[(g.senal.isin(['VGF','SCG2','NPTXR','vg_SCG2','vg_G3','vg_G5','vg_PRE','np_NPTX1']))&(g.modelo=='local')&(g.modo=='sola')].pivot(index='senal',columns='area',values='cambio').round(2).to_string())
def car_frames():
 for j in [3,5]:
  d,bb,x,_,_=carlyle(j)
  for k in TARGETS:
   if k in x and k not in d:d[k]=x[k]
  yield j,augment(d),bb
def run_car():
 rows=[];cv=[]
 for j,t,bb in car_frames():
  for k in list(TARGETS)+['vg_SCG2','vg_G3','vg_G5']:
   cv.append(dict(tabla=j,gen=k,n=len(t),alta=t.alta.sum(),completos=t[k].notna().sum() if k in t else 0))
  for group,u in [('alta',t[t.alta].copy()),('baja',t[~t.alta].copy()),('todos',t.copy())]:
   base=car.adjust(u,bb)
   model={'base':base,'panel':base+['PRE'],'ambas':base+['PRE','NRN1'],'varias':base+car.COPS,
     'total':base+car.COPS+['PRE','NRN1'],'scg2':base+['SCG2'],'sin_lote':car.BASE}
   for name in ['VGF','NPTXR','NRN1']+T5+['G3','G5','PRE','vg_SCG2','vg_G3','vg_G5','vg_PRE','np_NPTX1','vg_NPTXR','vg_RPH3A','vg_NRN1']:
    if name not in u:continue
    for how,cc in model.items():
     if name in cc or not set(cc)<=set(u):continue
     if group!='alta' and how not in ['base','ambas']:continue
     f,control,n0=car_models.clean_design(u,name,'cog',cc)
     if len(f)<len(control)+12:continue
     r=regress(f,name,'cog',control)
     prim=j==3 and group=='alta' and name=='vg_SCG2' and how in ['base','varias']
     if group=='alta' and (name in ['VGF','SCG2','vg_SCG2','vg_G3','vg_G5','NPTXR'] or how=='base'):
      r.update(check_lot(f,name,'cog',control))
      if prim:r['p_permutar']=csc.blocked(f,name,'cog',control,49999,281233)
     rows.append(dict(tabla=j,grupo=group,senal=name,modelo=how,principal=int(prim),n_original=n0,**r))
 g=pd.DataFrame(rows);t=g[g.principal.eq(1)].copy()
 if len(t):
  assert len(t)<=2
  t['holm']=holm(t.p);save(t,'vgf_angular_principal')
 save(g,'vgf_angular');save(cv,'vgf_angular_mapa')
 print(report(g[(g.tabla==3)&(g.grupo=='alta')&g.senal.isin(['VGF','SCG2','vg_SCG2','vg_G3','vg_G5','NPTXR'])&g.modelo.isin(['base','varias','ambas'])],'senal modelo n r p mejora mejora_entre_lotes',4))
if __name__=='__main__':create();tests();run_car()
