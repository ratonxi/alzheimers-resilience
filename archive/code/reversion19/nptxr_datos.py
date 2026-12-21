from itg_fondo import *
from otra_placa import eo25,eo22,score_ext
PRIMARY=['NPTXR','VGF']
REF2=['PRE','liberacion']
MEAS=['NPTXR','VGF','TOLLIP','NPTX1','GRIA2','SCG2','CHGB','PTPRN','SCG5','PCSK1N','CPE','SYNGR1','SYNGR3','SV2B','VAMP2','SV2A','CHGA','SCG3','GRIA3','PTPRN2']
TARGET=MEAS[:11]
REFG=['CHGB','SCG2','SCG5']
ADJ=CORE+['map','placas']
def copies(a,b,ann):
 u,v=[score_ext(x,ann)[0] for x in [a,b]]
 for k in MEAS:
  j=ann.index[ann.gen.eq(k)]
  if len(j)!=1:continue
  u[k]=a[j[0]];v[k]=b[j[0]]
 for df,x in [(u,a),(v,b)]:
  if all(k in df for k in REFG):df['graninas']=df[REFG].mean(axis=1,skipna=False)
  if all(k in df for k in ['VAMP2','SYP','SV2A','SV2B','SYNGR1','SYNGR3']):
   df['vesiculas']=df[['VAMP2','SYP','SV2A','SV2B','SYNGR1','SYNGR3']].mean(axis=1,skipna=False)
  if all(k in df for k in ['PLD3','ATG9A','LAMP1']):df['traza']=df[['PLD3','ATG9A','LAMP1']].mean(axis=1,skipna=False)
  df['calidad']=x.notna().mean(axis=1)
  df['mediana']=x.median(axis=1)
 return u,v
@lru_cache(1)
def common():
 d,a,b,ann,_=inputs()
 u,v=copies(a,b,ann)
 d,old1,old2,_=measured()
 restricted=ann.gen.isin(MEAS+['ATP8A1','TMEM30A','RPH3A','SEPT5','STX1A']+list(REFC['PRE']))
 neurons=ann.celula.isin(['Neuron','Ex','In'])&~restricted
 full=(a[d.alta].notna().all())&b.notna().all()
 ii=ann.index[neurons&full].tolist()
 assert len(ii)>75
 for df,x,old in [(u,a,old1),(v,b,old2)]:
  for k in ['PRE','VGF','NPTXR','liberacion','TOLLIP','flip','traza']:
   if k in old:assert np.allclose(df.loc[old.index,k],old[k],equal_nan=True),k
  df['neuronal']=x.loc[:,ii].mean(axis=1,skipna=False)
  for k in ['APP','MAPT','matriz','mielina','Oli','neurofil','directo','VES','TIS','POST','GFAP','mediana','calidad']:df[k]=old[k]
 return d,u.loc[d.alta],v,ann.iloc[ii]
@lru_cache(2)
def other(src='2025'):
 lab,a,b,ann,_=(eo25 if src=='2025' else eo22)()
 iscase=lab!='Control'
 u,v=copies(a,b,ann)
 d=pd.DataFrame({'dx':lab,'alta':iscase,'dem':iscase.astype(float)})
 return d,u.loc[iscase],v,ann
def sources_npt():
 for src,load in [('2026',common),('2025',other),('2022',lambda:other('2022'))]:
  d,u,v,ann=load()
  yield src,d,u,v,u-v.loc[u.index]
def dg_contrasts(src):
 if src=='2026':return [('AD','MCI'),('AD','Control'),('MCI','Control')]
 if src=='2025':return [('LOAD','Control'),('EOAD','Control'),('DS','Control')]
 return []
def safe_fit(z,x,y,cc):
 test=z[[x,y]+cc].dropna()
 if len(test)<len(cc)+13 or test[y].std()<1.e-9 or test[x].nunique()<2 or (test[cc].std()<1.e-10).any():return None
 M=matrix(test,cc+[x])
 if np.linalg.matrix_rank(M)<M.shape[1] or (M*np.linalg.pinv(M).T).sum(1).max()>.997:return None
 r=regress(z,x,y,cc)
 P=matrix(test,cc)
 e=test[x].values-P@np.linalg.pinv(P)@test[x].values
 r['info_x']=np.sum(e**2)/(test[x].var(ddof=0)*len(test))
 return r
def refset(t,k):
 return [z for z in REF2+['vesiculas','neuronal','graninas','traza','NPTXR','TOLLIP','NPTX1','GRIA2','VGF','mediana'] if z in t and z!=k and not (z=='graninas' and k in REFG)]
def inner(d,u,v,h,src):
 p=[]
 for key in TARGET+['PRE','liberacion','graninas','traza','neuronal','vesiculas','calidad','mediana']:
  if key not in h:continue
  for ref in ['bruto']+(refset(h,key) if key in ['NPTXR','VGF','TOLLIP'] else []):
   dv=h[key] if ref=='bruto' else h[key]-h[ref]
   for g in ['conjunto']+d.loc[h.index,'dx'].unique().tolist():
    t=dv if g=='conjunto' else dv[d.loc[h.index,'dx']==g]
    if t.notna().sum()<5:continue
    r=center(t)
    if r:p.append(dict(fuente=src,senal=key,referencia=ref,grupo=g,**r,**scale(r,np.log(2))))
 return p
def outer(d,u,v,h,src):
 out=[]
 for sp,t in [('placa',u),('vecina',v),('gradiente',h)]:
  for g1,g0 in dg_contrasts(src):
   z=d.join(t,how='inner')
   z=z[z.dx.isin([g0,g1])].copy()
   if z.dx.nunique()!=2:continue
   z['caso']=z.dx.eq(g1).astype(float)
   for key in TARGET+['PRE','liberacion','graninas','vesiculas','traza','neuronal','calidad','mediana','R_flip','lib_flip']:
    if key not in t:continue
    pre=[('sin',[])]
    if src=='2026' and sp!='gradiente':pre+=[('ajustado',ADJ)]
    if src=='2026' and sp=='gradiente':pre+=[('ajustado',ADJ)]
    for model,co in pre:
     modes=[('bruto','ninguna',co)]
     if key in ['NPTXR','VGF','TOLLIP']:
      if model=='ajustado':
       modes+=[('tecnica','ninguna',co+['mediana','calidad']),('glia','ninguna',co+['mielina','GFAP']),
            ('lesiones','ninguna',co+['lewy','tdp','macro','micro']),('conjunto','ninguna',co+REF2+['neuronal','graninas','traza'])]
      for ref in refset(t,key):
       modes+=[('razon',ref,co),('pendiente',ref,co+[ref])]
     for mode,ref,cc in modes:
      z['y']=z[key] if mode!='razon' else z[key]-z[ref]
      r=safe_fit(z,'caso','y',cc)
      if r:out.append(dict(fuente=src,espacio=sp,contraste=g1+'_'+g0,senal=key,modelo=model,modo=mode,referencia=ref,
                **r,**scale(r,np.log(2))))
 return out
def main():
 iq=[];oq=[]
 for src,d,u,v,h in sources_npt():
  iq+=inner(d,u,v,h,src)
  oq+=outer(d,u,v,h,src)
 i=pd.DataFrame(iq);o=pd.DataFrame(oq)
 save(i,'npx_pares');save(o,'npx_grupos');save(common()[3],'npx_neuronas')
 p=o[(o.fuente=='2026')&(o.contraste=='AD_MCI')&(o.senal.isin(PRIMARY))&o.espacio.isin(['placa','vecina'])&
    o.referencia.isin(REF2)&o.modelo.eq('ajustado')].copy()
 assert len(p)==16
 p['holm']=holm(p.p);save(p,'npx_principal')
 print(report(p,'espacio senal modo referencia n cambio cambio_li cambio_ls p holm info_x',5))
 print(o[o.senal.isin(PRIMARY+['PRE','liberacion','TOLLIP','graninas','neuronal','mediana','vesiculas','NPTX1'])&o.modo.eq('bruto')&o.modelo.eq('sin')].pivot(index='senal',columns=['espacio','contraste'],values='cambio').round(1).to_string())
 print(report(i[i.senal.isin(PRIMARY)&i.grupo.eq('conjunto')&i.referencia.isin(REF2+['bruto','graninas'])],'fuente senal referencia n cambio cambio_li cambio_ls p mas p_signos',4))
if __name__=='__main__':main()
