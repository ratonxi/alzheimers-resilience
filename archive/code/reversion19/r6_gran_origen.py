from r6_gran_controles import *
from itertools import product,combinations
from scipy.special import comb
A1=['GSE263468','GSE129308'];B1=['GSE157827','297004'];C1=['GSE147528','Rexach','243292'];D1=['GSE188545'];E1=['272082'];F1=['222494']
FAMILIES={'seis':[A1,B1,C1,D1,E1,F1],'cinco':[A1+E1,B1,C1,D1,F1],'tres':[D1,E1,F1]}
def overall(d,serie,nb='n'):
 x=d.loc[list(serie)]
 w=np.sqrt(x[nb]);stat=w@x.z/np.linalg.norm(w)
 worst=max([(w@x.z-w.loc[j]*x.at[j,'z'])/np.sqrt(w@w-w.loc[j]**2) for j in serie])
 return dict(series=len(x),orden=' '.join(serie),n=int(x[nb].sum()),neg=(x.r<0).sum(),z=stat,p=2*ndtr(-abs(stat)),sin_una=worst)
def byset(t,v,c):
 out=[]
 for nm,lst in FAMILIES.items():
  for j,sub in enumerate(product(*lst)):
   if not set(sub)<=set(t.index):continue
   out.append(dict(conjunto=nm,indice=j+1,clase=c,senal=v,**overall(t,sub)))
 return out
def source():
 z=tab('r6_granulos_datos');y=tab('r6_gran_ceros_detalle')
 alt=tab('r6_gran_perm_quita')
 r=[];p=[]
 for c in WAYS:
  w=z[z.clase.eq(c)]
  for variant in ['base','firme','autor','sinprof']:
   for g in ([BASE,'quita_VGF','otras_ves','procesa_ves','gr','ves','suma','SCG2_ves','SCG3_ves','VGF_ves'] if variant=='base' else [BASE]):
    dat=w[w.version.eq(variant)&w.senal.eq(g)].set_index('serie')
    name=g if variant=='base'else variant
    r+=byset(dat,name,c)
    if name==BASE:
     full=dat.sort_values('p')
     for k in range(1,len(full)+1):
      a=full.p.iloc[k-1]
      p.append(dict(clase=c,signos_neg=int((full.r<0).sum()),al_menos=k,serie=full.index[k-1],p_k=a,bonf=min(1.,a*(len(full)-k+1)),bonf_desc=min(1.,(len(full)-k+1)*np.sort(np.where(full.r<0,full.p/2,1.-full.p/2))[k-1])))
  for met in ['suma_directa','miembros']:
   dat=y[y.metodo.eq(met)&y.clase.eq(c)].set_index('serie').drop(columns='n').rename(columns={'usados':'n'})
   r+=byset(dat,met,c)
 r=pd.DataFrame(r);p=pd.DataFrame(p)
 nm=['clase','conjunto','senal']
 s=r.groupby(nm,as_index=False).agg(variantes=('n','size'),menos=('n','min'),mas=('n','max'),neg_min=('neg','min'),z_mejor=('z','min'),z_peor=('z','max'),p_max=('p','max'),quita_max=('sin_una','max'))
 save(r,'r6_gran_origen');save(s,'r6_gran_origen_limites');save(p,'r6_gran_origen_parcial')
 print(report(s[(s.clase=='S-E')&((s.conjunto=='seis')|s.senal.eq(BASE))],'senal conjunto variantes menos mas neg_min z_mejor z_peor p_max quita_max',7))
 print(report(p[p.clase=='S-E'].head(4),'serie al_menos p_k bonf bonf_desc',6))
 print(report(alt[alt.clase=='S-E'],'serie n b omite_min omite_max p',4))
def design0(data,lab):
 sub=[(k[2],*v)for k,v in data.items() if k[0]==lab]
 keys=[k[0]for k in sub]
 idx=pd.Index(keys)
 n=np.array([len(k[1]) for k in sub])
 designs=[];labels=[]
 for nm,lst in FAMILIES.items():
  for j,sel in enumerate(product(*lst)):
   a=np.sqrt(n)*np.isin(keys,sel)
   assert np.sum(a>0)==len(lst)
   designs.append(a/np.linalg.norm(a));labels.append(nm)
 for b in ['inicial','nueva']:
  a=np.sqrt(n)*np.isin(keys,[k[2]for k in data if k[0]==lab and k[1]==b])
  designs.append(a/np.linalg.norm(a));labels.append('bloques')
 return sub,np.array(designs),np.array(labels)
def zcontrol(data,lab,picks):
 sub,M,labels=design0(data,lab)
 z=[]
 for k,r,H,df,x in sub:
  v=np.zeros((len(r),len(picks)))
  for j,w in enumerate(W):v+=x[:,picks[:,j]]*w
  rr=np.clip(r@unit(H@stats.rankdata(v,axis=0)),-1.,1.)
  p=np.clip(2*stdtr(df,-abs(rr)*np.sqrt(df/np.maximum(1.-rr*rr,1.e-14))),1.e-14,1.)
  z.append(-np.sign(rr)*ndtri(p*.5))
 y=M@np.stack(z)
 out={l:-y[labels==l].max(axis=0) for l in ['seis','cinco','tres','bloques']}
 out['signos']=(np.stack(z)<0).sum(axis=0)
 return pd.DataFrame(out)
def exact():
 d,t=getfull()
 gl=t.index.get_indexer(GG)
 u=[];vals=[]
 for kind in ['principal','dispersion']:
  mm,_=candidates(t,kind,50)
  choices=np.array(list(product(*(mm[g] for g in G))))
  choices=np.unique(np.sort(choices,axis=1),axis=0)
  choices=choices[(np.diff(choices,axis=1)>0).all(axis=1)]
  u.append((kind,np.vstack([gl,np.column_stack([choices,np.tile(gl[3:],(len(choices),1))])])))
  print(kind,len(choices),flush=True)
 used=np.unique(np.vstack([x for k,x in u]))
 names=t.index[used]
 data=formdata(d,names)
 agg=tab('r6_gran_origen_limites');refs=tab('r6_granulos_meta')
 for k,x in u:
  q=np.searchsorted(used,x)
  for cl in ['S-E','P-E','S']:
   r=pd.concat([zcontrol(data,cl,q[i:i+10000])for i in range(0,len(q),10000)],ignore_index=True)
   for nm in ['seis','cinco','tres']:
    assert np.isclose(-agg[(agg.conjunto==nm)&agg.clase.eq(cl)&agg.senal.eq(BASE)].z_peor.item(),r.at[0,nm])
   assert np.isclose(-refs[refs.clase.eq(cl)&refs.senal.eq(BASE)&refs.version.eq('base')].z.max(),r.at[0,'bloques'])
   for j in r:
    obs=r.at[0,j];dist=r.loc[1:,j]
    ii=dist.nlargest(3).index[0]
    vals.append(dict(conjunto=k,clase=cl,comparacion=j,observado=obs,alternativas=len(dist),iguales_o_mejores=int((dist>=obs-1.e-7).sum()),fraccion=(dist>=obs-1.e-7).mean(),mejor=dist.max(),q975=dist.quantile(.975),mediana=dist.median(),ejemplo_max=' '.join(names[q[ii,:3]])))
   print(k,cl,len(r),flush=True)
   save(vals,'r6_gran_origen_exacta')
 w=pd.DataFrame(vals)
 print(report(w[w.clase=='S-E'],'conjunto comparacion observado alternativas iguales_o_mejores mejor ejemplo_max',5))
if __name__=='__main__':source();exact()
