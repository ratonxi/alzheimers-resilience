from estadistica import *
from transferir import *
from itertools import combinations
from functools import lru_cache
from scipy import stats
# Permutaciones exactas de rangos del marcador manteniendo las cuentas de los grupos de exposición.
@lru_cache(maxsize=32)
def distribution(n0,n1,n2):
 n=n0+n1+n2
 if n2==0:
  ix=np.array(list(combinations(range(n),n1)),dtype='int16');mat=np.zeros((len(ix),n),dtype=np.float32)
  np.put_along_axis(mat,ix,1.,axis=1)
 else:
  rows=[];base=np.arange(n)
  for a in combinations(range(n),n2):
   rem=base[~np.isin(base,a)]
   for b in combinations(rem,n1):
    w=np.zeros(n);w[list(a)]=2.;w[list(b)]=1.;rows.append(w)
  mat=np.stack(rows)
 y=stats.rankdata(mat[0])
 lut={k:y[mat[0]==k][0] for k in np.unique(mat[0])}
 W=sum((mat==k)*item for k,item in lut.items())
 return unorm(W-W.mean(axis=1,keepdims=True),1)
def exact(x,y):
 x=np.asarray(x);y=np.asarray(y);assert len(y)==len(x)
 levels,idx,counts=np.unique(x,return_inverse=True,return_counts=True)
 if len(levels)<2 or len(y)<5 or np.std(y)<1e-10:return np.nan,np.nan,np.nan
 if len(levels)==2 and counts.min()<2:return np.nan,np.nan,np.nan
 W=distribution(int(counts[0]),int(counts[1]),int(counts[2]) if len(counts)>2 else 0)
 v=stats.rankdata(y);u=stats.rankdata(x)
 vs=unorm(v-v.mean());r=unorm(u-u.mean())@vs
 p=np.mean(abs(W@vs)>=abs(r)-1.e-9)
 return r,p,len(W)
def run():
 z=read(R/'geo_donantes.tsv')
 x=read(R/'geo_marcadores.tsv')
 out=[];counts=[];cross=[];exc=[]
 for (num,reg),s in z.groupby(['serie','region']):
  for v,k in s.groupby('variante'):
   for name,f in [('umbral',k.Sst>=20),('minimo',k.Sst>=5),('denominador',k.neur>=200)]:
    sel=k[f].copy()
    for test,c,y,call in [
     ('fraccion',sel.neur>0,(sel.Sst+.5)/(sel.neur+1),True),
     ('marcador',sel.Sst>0,1e6*(sel.mol+.5)/(sel.umi+1),True),
     ('detect4000',sel.n4>=(15 if name=='umbral' else 5),(sel.s4+.5)/(sel.n4+1),True),
     ('detect1500',sel.n15>=(15 if name=='umbral' else 5),(sel.s15+.5)/(sel.n15+1),False),
     ('crudo',sel.Sst>=5,(sel.hits+.5)/(sel.Sst+1),False),
     ('fraccion_inh',sel.inh>0,(sel.Sst+.5)/(sel.inh+1),False),
     ('rendimiento',sel.med_umi.notna(),sel.med_umi,False),
     ('GRIA1_Vip',sel.Vip>=20,(sel.GRIA1+.5)/(sel.umi_Vip+1)*1e6,False),
     ('GRIA2_Vip',sel.Vip>=20,(sel.GRIA2+.5)/(sel.umi_Vip+1)*1e6,False)]:
     if v!='principal' and name=='denominador':continue
     dat=sel[c].copy();values=y[c];dx=dat.dx
     r,p,np0=exact(dx,values)
     hi=6 if reg in ['SFG','EC'] else 1
     fc=100*np.expm1(np.log(values[dx==hi]).mean()-np.log(values[dx==0]).mean())
     out.append([num,reg,v,name,test,call,len(dat),len(k)-len(dat),sum(dx==0),sum(dx==hi),values[dx==0].median(),values[dx==hi].median(),fc,r,p,np0])
    if name=='umbral' and v=='principal':
     for r0 in k.itertuples():
      exc.append([num,reg,r0.id,r0.dx,r0.qc,r0.acepta,r0.neur,r0.Sst,r0.n4,r0.Sst>=20,r0.Sst>=20 and r0.n4>=15])
   if v=='principal':
    counts.append([num,reg,len(k),k.qc.sum(),k.acepta.sum(),k.neur.sum(),k.Sst.sum(),np.sum(k.Sst>=20),np.sum((k.Sst>=20)&(k.n4>=15))])
  u=x[(x.serie==num)&(x.region==reg)]
  # Sólo marcadores reservados, la concordancia es interna al perfil molecular, sin etiqueta histológica.
  for a,b,gen in [('Sst','otras_inh','SST'),('inh','exc','GAD'),('exc','inh','SLC17A7'),('Sst','exc','LHX6'),('Sst','exc','SLC32A1')]:
   agg=u[u.tipo==a][['id',gen,'total','n']].merge(u[u.tipo==b][['id',gen,'total','n']],on='id',suffixes=['a','b'])
   sub=agg[(agg.na>=10)&(agg.nb>=10)]
   logFC=np.log2((sub[gen+'a']+.5)/(sub.totala+1)*((sub.totalb+1)/(sub[gen+'b']+.5)))
   cross.append([num,reg,gen,a,b,len(sub),(logFC>0).sum(),np.median(logFC) if len(sub) else np.nan])
 a=pd.DataFrame(out,columns=['serie','region','filtro','seleccion','medida','primaria','n','fuera','n_bajo','n_alto','med_bajo','med_alto','dif_pct','rho','p','permutaciones'])
 a['q']=a.groupby(['filtro','seleccion','primaria']).p.transform(bh)
 save(a,'replicacion')
 save(pd.DataFrame(cross,columns=['serie','region','marcador','tipo','control','n','pos','mediana_log2']),'replica_marcadores')
 save(pd.DataFrame(counts,columns=['serie','region','n','qc','acepta','neur','Sst','util','util4000']),'replica_totales')
 save(pd.DataFrame(exc,columns=['serie','region','id','dx','qc','acepta','neur','Sst','n4','valida','valida4']),'replica_exclusiones')
 print(a[(a.filtro=='principal')&(a.seleccion=='umbral')&a.primaria][['serie','region','medida','n','n_bajo','n_alto','dif_pct','rho','p','q']].round(4).to_string(index=False))
if __name__=='__main__':run()
