from respuesta import *
from patch_electrica import readpatch,FEATURES,covars,samples
from scipy.spatial import cKDTree
def eweights(t,genes):
 z=covars(t,'subtipo');H,_=proj(z)
 G=unorm(H@t[genes].to_numpy())
 y=unorm(H@t[FEATURES].to_numpy())
 return G.T@y
def panels(X,panel,B=4999):
 # Selección competitiva de paneles cercanos por media, dispersión y detección. Sin etiquetas clínicas.
 prop=np.c_[X.mean(axis=0),X.std(axis=0),(X>0).mean(axis=0)]
 prop=(prop-prop.mean(axis=0))/np.maximum(prop.std(axis=0),1e-8)
 other=np.flatnonzero(~panel)
 match=other[cKDTree(prop[other]).query(prop[panel],k=80)[1]]
 # Evitar duplicados incluso entre los controles emparejados de dos genes similares.
 gen=np.random.default_rng(998)
 out=np.zeros((B,len(match)),np.int32)
 for j,near in enumerate(match):
  used=out[:,:j]
  rank=gen.integers(24,size=B)
  out[:,j]=near[rank]
  while j:
   rep=np.flatnonzero((used==out[:,[j]]).any(axis=1))
   if not len(rep):break
   rank[rep]=(rank[rep]+1)%len(near)
   assert not (rank[rep]>=len(near)-1).any()
   out[rep,j]=near[rank[rep]]
 return out
def one(X,sub,ppl,chan,t,ct,spec):
 ok=((X>=5).mean(axis=0)>=.5)&((X>0).mean(axis=0)>=.75)&~GD.simbolo.duplicated(False).to_numpy()
 f=GD[ok].reset_index(drop=True)
 sel=f.simbolo.isin(chan).to_numpy()
 symbol=f.simbolo[sel].tolist()
 a=np.log2(.5+1e6*X[:,ok]/X.sum(axis=1,keepdims=True))
 ctr=panels(a,sel);weights=eweights(t,symbol)
 ds=[];tg=[]
 for lab,y,cov in [('tau',P.loc[ppl,'tau_MTG'].rank(pct=True),AGE),('calidad',P.loc[ppl,'tau_MTG'].rank(pct=True),AGE+Q),('casi',P.loc[ppl,'casi'],BASE),('casi_Sst',P.loc[ppl,'casi'],BASE+['sfrac'])]:
  poi=P.assign(sfrac=odds(mtg)).loc[ppl,cov]
  good=(poi.notna().all(axis=1)&y.notna()&(ppl.isin(ids) if lab.startswith('casi') else True)).to_numpy()
  h,df=proj(poi[good]);vx=unorm(h@a[good]);yy=h@y[good].to_numpy();rng=np.random.default_rng(119)
  r=unorm(yy)@vx;odd=r[sel]
  p=stats.t.sf(abs(odd)*np.sqrt((df-1)/(1-odd**2)),df-1)*2
  for j,k in enumerate(symbol):tg.append([ct,spec,lab,good.sum(),k,odd[j],p[j],*weights[j]])
  null=unorm(rng.permuted(np.broadcast_to(yy,(19999,len(yy))),axis=1)@h,1)@vx[:,sel]
  ro=r[ctr]
  for name,reduce,absolute in [('media',lambda x:x.mean(axis=-1),True),('magnitud',lambda x:np.abs(x).mean(axis=-1),False)]:
   obs=reduce(odd);lt=reduce(null);bg=reduce(ro)
   fun=np.abs if absolute else lambda x:x
   pp=np.mean(fun(lt)>=fun(obs));pc=np.mean(fun(bg)>=fun(obs))
   ds.append([ct,spec,lab,good.sum(),len(symbol),name,obs,(1+pp*len(null))/(len(null)+1),(1+pc*len(ro))/(len(ro)+1),np.median(bg)])
  # Alineación entre correlaciones humanas. La dirección eléctrica deriva exclusivamente del conjunto de cirugía.
  w=unorm(weights-weights.mean(axis=0))
  observed=unorm(odd-odd.mean())@w
  random=unorm(null-null.mean(axis=1,keepdims=True),1)@w
  rand2=unorm(ro-ro.mean(axis=1,keepdims=True),1)@w
  for j,k in enumerate(FEATURES):
   obs=observed[j]
   pp=(1+(abs(random[:,j])>=abs(obs)).sum())/(len(null)+1)
   pc=(1+(abs(rand2[:,j])>=abs(obs)).sum())/(len(ro)+1)
   ds.append([ct,spec,lab,good.sum(),len(symbol),k,obs,pp,pc,np.median(rand2[:,j])])
 return ds,tg
def main():
 raw,chan=readpatch();t=dict(samples(raw))['revisada']
 ds=[];tg=[]
 for ct in ['Sst','Pvalb','Vip']:
  index,X,n=load(ct)
  use=index[n>=20]
  a,b=one(X[index.get_indexer(use)].astype(float),None,use,chan,t,ct,'MTG')
  ds+=a;tg+=b
  print(ct,len(a),len(b),flush=True)
 f=pd.DataFrame(ds,columns=['tipo','fuente','ajuste','n','genes','medida','valor','p_donantes','p_panel','mediana_fondo'])
 f['q_donantes']=bh(f.p_donantes);f['q_panel']=bh(f.p_panel)
 f['p_union']=np.maximum(f.p_donantes,f.p_panel);f['q_union']=bh(f.p_union)
 save(f,'canales_panel')
 g=pd.DataFrame(tg,columns=['tipo','fuente','ajuste','n','gen','r_Seattle','p']+['r_'+k for k in FEATURES]);g['q']=bh(g.p)
 save(g,'canales_genes')
 print(f[(f.tipo=='Sst')&f.ajuste.isin(['tau','casi'])].round(4).to_string(index=False),flush=True)
 print(f.nsmallest(4,'p_union').to_string(index=False))
if __name__=='__main__':main()
