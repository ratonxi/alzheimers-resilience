from vgf_humano import *
from itertools import permutations,combinations
def one(y,x):
 u=unorm(y-y.mean());v=unorm(x-x.mean());r=u@v
 rr=np.array([v[list(j)] for j in permutations(range(len(y)))])@u
 p=np.mean(abs(rr)>=abs(r)-1.e-10)
 fun=np.arange(4);groups=[list(p) for p in permutations(fun)]
 both=np.array([list(g)+[i+4 for i in h] for g in groups for h in groups])
 normal=np.arange(8)>=4
 a=y-y.mean();b=x-x.mean()
 for ix in [normal,~normal]:a[ix]-=a[ix].mean();b[ix]-=b[ix].mean()
 r1=unorm(a)@unorm(b);rs=unorm(b)[both]@unorm(a)
 ps=np.mean(abs(rs)>=abs(r1)-1.e-10)
 labels=np.zeros((70,8))
 for j,sub in enumerate(combinations(range(8),4)):labels[j,list(sub)]=1
 dif=(2*labels-1)/4
 E=dif@np.c_[x,y]
 return [r,p,r1,ps,E[-1,0],np.mean(abs(E[:,0])>=abs(E[-1,0])-1.e-10),E[-1,1],np.mean(abs(E[:,1])>=abs(E[-1,1])-1.e-10)]
def run():
 with zipfile.ZipFile(D/'literatura/cn2c00222_si_005.xlsx') as c:
  s=shared(c);d=pd.DataFrame(rows(c,3,s)).fillna('');d=d.iloc[1:].reset_index(drop=True)
  assert len(d)==161
  spec=d.iloc[:,[13+i for i in range(12) if i%3!=2]+[27+i for i in range(12) if i%3!=2]].apply(pd.to_numeric,errors="coerce").to_numpy().reshape(len(d),8,2)
  assert np.isfinite(spec).all()
  quant=d.iloc[:,[43+i for i in range(12) if i%3!=2]+[57+i for i in range(12) if i%3!=2]].apply(pd.to_numeric,errors="coerce").to_numpy().reshape(len(d),8,2)
  print('ceros',int((quant<=0).sum()),'completos',(spec.sum(axis=2)>0).all(axis=1).sum(),flush=True)
  print('cubiertos',d.C[spec.sum(axis=2).min(axis=1)>0].value_counts().to_dict(),flush=True)
  valid=quant.min(axis=(1,2))>0
  results=[]
  for key,sel in [('imputado',valid),('algun_espectro',valid&(spec.sum(axis=2)>0).all(axis=1)),('dos_repeticiones',valid&(spec>0).all(axis=(1,2)))]:
   for meta in ['log','rangos']:
    y=[]
    for gene in ['VGF','SST']:
     use=sel&d.C.eq(gene).to_numpy()
     if not use.any():break
     V=np.log2(quant[use]).mean(axis=2).T
     if meta=='rangos':V=stats.rankdata(V,axis=0)
     result=index(pd.DataFrame(V))
     y.append((result,int(use.sum())))
    if len(y)!=2:continue
    values=one(y[1][0],y[0][0])
    results.append([key,meta,8,y[0][1],y[1][1],*values])
  z=pd.DataFrame(results,columns=['criterio','escala','n','vgf','sst','r','p','r_dentro','p_dentro','dif_vgf','p_vgf','dif_sst','p_sst'])
  save(z,'vgf_ucsd');print(z.round(4).to_string(index=False))
if __name__=='__main__':run()
