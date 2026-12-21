from ovillos_mezcla import *
from math import comb
from scipy.special import comb as fcomb
from scipy.stats import rankdata
from itertools import combinations
def chemistry():
 v,c=meta();key=dict()
 with tarfile.open(DIR/'GSE129308_RAW.tar','r') as ar:
  for name in ar.getnames():
   code=Path(name).name.split('_')[0]
   if code not in set(v.gsm)|set(c.gsm):continue
   with h5py.File(io.BytesIO(ar.extractfile(name).read()),'r') as h:
    key[code]=str(h.attrs['chemistry_description']).split(' ')[-1]
 u=pd.concat([v,c],ignore_index=True)
 vec=u.gsm.map(key)
 assert vec[:16].eq('v2').all() and vec[16:].eq('v2').sum()==vec[16:].eq('v3').sum()==4
 return vec
@lru_cache(None)
def pm2(na,nb):
 n=na+nb
 assert comb(n,na)<=1.e6
 a=np.array(list(combinations(range(n),na)))
 op=np.full((len(a),n),-1./nb)
 op[np.arange(len(a))[:,None],a]=1./na
 return op
def diff2(a,b):
 y=np.r_[a,b];v=a.mean()-b.mean()
 z=stats.ttest_ind(a,b,equal_var=False)
 p=(abs(pm2(len(a),len(b))@y)>=abs(v)-1.e-11).mean()
 ci=z.confidence_interval()
 rem=np.r_[(a.sum()-a)/(len(a)-1)-b.mean(),a.mean()-(b.sum()-b)/(len(b)-1)]
 r=dict(na=len(a),nb=len(b),m_a=a.mean(),m_b=b.mean(),b=v,li=ci.low,ls=ci.high,p=p,p_welch=z.pvalue,p_u=stats.mannwhitneyu(a,b,method='exact').pvalue,menores=(a[:,None]<b[None,:]).sum(),omite_min=rem.min(),omite_max=rem.max())
 return r|scale(r,np.log(2.))
def groupings(chem):
 at0=np.arange(0,16,2);at1=np.arange(1,16,2)
 ci=np.arange(16,24);c2=ci[chem[16:].eq('v2').values];c3=ci[chem[16:].eq('v3').values]
 return [('AT8-_v2',at0,c2),('AT8+_v2',at1,c2),('AT8-_v3',at0,c3),('AT8+_v3',at1,c3),('control2_3',c2,c3)]
def ranges(chem):
 h=np.load(C/'ovillos_somas.npz');c=np.load(C/'ovillos_sanos.npz')
 gene=pd.Index(h['genes'])
 count=np.vstack([h['inicial'],c['y'].sum(1)])
 targets=['DBT','PAFAH1B3']
 unique=(~gene.duplicated(keep=False))&(np.median(count,axis=0)>=5)
 expr=normalized(count)[:,unique];g=gene[unique]
 xx=pd.DataFrame(np.log2(expr),columns=g)
 tm=np.median(count[:,unique],axis=0);m=pd.Series(tm,index=g)
 f,g0=targets
 rows=[];estim=[]
 for tag,a,b in groupings(chem)+[('AT8-_ambos',np.arange(0,16,2),np.arange(16,24)),('AT8+_ambos',np.arange(1,16,2),np.arange(16,24))]:
  for off in [.1,.5,2.]:
   x=pd.DataFrame(np.log2(expr-.5+off),columns=g)
   z=x.iloc[a].mean()-x.iloc[b].mean()
   gap=z[f]-z[g0]
   for width in [1.25,2.,4.,np.inf]:
    ss=[z[(m>=m[y]/width)&(m<=m[y]*width)] for y in targets]
    # count ordered pairs with a contrast at least as large in the negative direction, without enumerating all
    tot=np.prod([len(h0) for h0 in ss])-len(ss[0].index.intersection(ss[1].index))
    n=np.searchsorted(np.sort(ss[0].values),ss[1].values+gap+1.e-11,side='right').sum()
    if gap>=-1.e-11:n-=len(ss[0].index.intersection(ss[1].index))
    rows.append(dict(contraste=tag,offset=off,rango=width if np.isfinite(width) else 0.,m_DBT=m[f],m_PAFA=m[g0],n1=len(ss[0]),n2=len(ss[1]),total=tot,iguales_o_menores=n,fraccion=n/tot,cambio=100*np.expm1(gap*np.log(2.))))
   for k,v in [('DBT',x[f]),('PAFAH1B3',x[g0]),('DBT/PAFAH1B3',x[f]-x[g0])]:
    estim.append(dict(contraste=tag,offset=off,gen=k,**diff2(v.to_numpy()[a],v.to_numpy()[b])))
 return pd.DataFrame(rows),pd.DataFrame(estim)
def main():
 ch=chemistry();u=lab();u['quimica']=ch
 rows=[];interval=[];qc=[]
 for tag,a,names,num,depth in simulations():
  x=extract(a,names)
  if tag=='todos':u['prof']=np.log(depth)
  for title,j,k in groupings(ch):
   for gen in FIVE+RAT0+['DBT','PAFAH1B3','PDHA1','PDHB','MPC1','MPC2']:
    y=x[gen].values
    rows.append(dict(modelo=tag,contraste=title,gen=gen,**diff2(y[j],y[k])))
    if tag in ['todos','igual_umi'] and title.startswith('AT8-_'):
     hi=np.maximum(y[0:16:2],y[1:16:2]);lo=np.minimum(y[0:16:2],y[1:16:2])
     for ht,z in [('alto',hi),('bajo',lo)]:interval.append(dict(modelo=tag,contraste=title,extremo=ht,gen=gen,**diff2(z,y[k])))
   if tag=='todos':
    for v in ['edad','mujer','rin','pmi','prof']:
     vals=u[v].values
     qc.append(dict(contraste=title,rasgo=v,media1=vals[j].mean(),media2=vals[k].mean(),orden=(vals[j,None]>vals[k][None,:]).sum()/(len(j)*len(k))))
 v=pd.DataFrame(rows);v['holm']=holm(v.p)
 use=v.contraste.isin(['AT8-_v2','AT8+_v2'])&v.gen.eq('DBT/PAFAH1B3')&v.modelo.eq('todos')
 v.loc[use,'holm2']=holm(v.loc[use,'p'])
 save(v,'dbt_quimica')
 save(qc,'dbt_quimica_cov')
 save(interval,'dbt_quimica_cotas')
 r,d=ranges(ch)
 save(r,'dbt_rangos');save(d,'dbt_offset')
 print(report(v[(v.gen=='DBT/PAFAH1B3')&v.modelo.isin(['todos','igual_umi','clase_umi'])],'modelo contraste na nb cambio p p_welch menores holm2',5))
 print(report(r[(r.offset==.5)&(r.rango==1.25)],'contraste total iguales_o_menores fraccion cambio',5))
if __name__=='__main__':main()
