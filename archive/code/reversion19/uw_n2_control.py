from uw_n2 import *
import warnings
warnings.filterwarnings('ignore',message='All-NaN slice encountered')
def matrix_peptides(reg):
 m,v,q,ref=l2(reg)
 d,_,w=merged(reg)
 mask=d.alta.to_numpy()
 # Robust centering of each peptide without using group information.
 mu=np.nanmedian(v,axis=1)
 centered=v-mu[:,None]
 values=pd.DataFrame(centered)
 usable=(m['missing']<=2)&(m.np>=2)
 sums=values[usable].groupby(m.prot).transform('sum').reindex(m.index).to_numpy()
 counts=values[usable].groupby(m.prot).transform('count').reindex(m.index).to_numpy()
 oo=np.divide(sums-centered,counts-1,out=np.full_like(v,np.nan),where=counts>1)
 rest=centered-oo
 target=(m.nombre=='N2').fillna(False).to_numpy()
 assert target.sum()==1
 row=np.flatnonzero(target)[0]
 assert np.nanstd(rest[row]+np.mean(v[(m.prot.eq('Q9NPD7') & ~target).values],axis=0)-v[row])<1e-8
 other=(pd.Series(mu).where(usable).groupby(m.prot).transform('sum')-mu)
 n=usable.astype(int).groupby(m.prot).transform('sum')
 m['largootro']=(n-1).clip(lower=1)
 m['otra']=other/m.largootro
 # require all observations nonmissing where N2 actually observed, allow up to 2 missing overall
 k=mask&np.isfinite(rest[row])
 valid=usable&(np.isfinite(rest[:,k]).sum(1)==k.sum())
 freq=m[m.prot.ne('Q9NPD7')&valid]
 pools={}
 U=m.loc[row]
 for title,sub in [('todos',freq),('c3',freq[freq.nC>=3]),('c2',freq[freq.nC>=2]),('c1',freq[freq.nC==1]),
                   ('largo',freq[freq.largo>=21]),('intensidad',freq[abs(freq.abundancia-U.abundancia)<.5]),
                   ('senales',freq[(abs(freq.abundancia-U.abundancia)<1)&(abs(freq.otra-U.otra)<1)]),
                   ('longitud_intensidad',freq[(abs(freq.abundancia-U.abundancia)<1)&(abs(freq.largo-U.largo)<=5)]),
                   ('cist_intensidad',freq[(abs(freq.abundancia-U.abundancia)<1)&(freq.nC>=1)]),
                   ('cist2_intensidad',freq[(abs(freq.abundancia-U.abundancia)<1)&(freq.nC>=2)])]:
  pools[title]=sub.index.to_numpy()
 gap=((freq.abundancia-U.abundancia)/.85)**2+((freq.otra-U.otra)/1.2)**2+((freq.nC-U.nC)/1.5)**2+((freq.largo-U.largo)/5.5)**2+np.log2(freq.largootro/U.largootro)**2/4
 for nnb in [25,100,250]:
  pools['vecinos'+str(nnb)]=gap.sort_values().loc[lambda a:~freq.prot.loc[a.index].duplicated()].index.to_numpy()[:nnb]
 return d,m,v,rest,row,pools,k
def per_prot(res,m,ii):
 a=pd.DataFrame(res[ii])
 return a.groupby(m.iloc[ii].prot.values).median().median(axis=0).values
def review_controls(reg):
 d,m,v,rest,row,pools,k=matrix_peptides(reg)
 stx=d[k].copy()
 stx['respuesta']=rest[row,k]
 stx['global']=np.nanmedian(v[:,k],axis=0)
 stx['otra']=(v[m.nombre.eq('N1a').fillna(False)][0,k]+v[m.nombre.eq('N1b').fillna(False)][0,k])/2
 A=rest[:,k]
 adm=stx.rad.eq(0).to_numpy()
 # Estimate for each peptide within its single protein, excluding that peptide.
 info=[];other=[];by=[]
 for label,idx in pools.items():
  if len(idx)<4:continue
  # Each protein receives one vote in the background estimate.
  r0=per_prot(A,m,idx)
  p=stx.assign(control=r0,descontada=stx.respuesta-r0)
  adjsets=[('crudo',[]),('origen',['edad','mujer','cohorte'])]
  for tag,adj in adjsets:
   u=run_matrix(np.c_[A[row],A[idx].T],stx.rad,matrix(stx,adj))
   est=u.iloc[0];rr=u.iloc[1:].reset_index(drop=True)
   jj=m.iloc[idx]
   rate=np.mean(rr.b>=est.b-1.e-7);rt=np.mean(abs(rr.r)>=abs(est.r)-1.e-7)
   info.append(dict(region=reg,fondo=label,modelo=tag,peptidos=len(idx),proteinas=jj.prot.nunique(),cist=jj.nC.median(),largo=jj.largo.median(),
     abundancia=jj.abundancia.median(),otra=jj.otra.median(),contraste=est.b,p=est.p,r=est.r,q=bh(u.p)[0],rango_b=1+int(sum(rr.b>=est.b-1.e-7)),
     rango_r=1+int(sum(abs(rr.r)>=abs(est.r)-1.e-7)),rango_p=1+int(sum(rr.p<=est.p)),igual_b=rate,igual_r=rt,
     p10=rr.b.quantile(.10),mediana_b=rr.b.median(),p90=rr.b.quantile(.90),n_control_positivo=np.mean(rr.b>0),
     corr_directa=stx.respuesta.corr(p.control)))
   for dep,a in [('control',adj),('descontada',adj),('respuesta',adj+['control'])]:
    b=effect(p,dep,a)
    if b:other.append(dict(region=reg,fondo=label,modelo=tag,estimador=dep,**b))
 for variable in ['N1a','N1b','PRE','otra','global','APP17','TauSeg']:
  for sub,z in [('toda',stx),('ADD',stx[stx.rad==0]),('RAD',stx[stx.rad==1])]:
   m0=regress(z,variable,'respuesta')
   by.append(dict(region=reg,covariable=variable,grupo=sub,**m0))
 return info,other,by
def main():
 rows=[[],[],[]]
 for region in ['HIPP','SMTG','IPL']:
  for a,b in zip(rows,review_controls(region)):a.extend(b)
 p,q,r=map(pd.DataFrame,rows)
 for j,u in zip(['fondo','resto','cor'],[p,q,r]):save(u,'uw_n2_'+j)
 print(report(p[(p.modelo=='crudo')&((p.region=='HIPP')|(p.fondo.isin(['todos','vecinos100'])))],
   'region fondo peptidos cist abundancia otra contraste p q rango_b rango_r mediana_b p90 corr_directa',4))
 print(report(q[(q.modelo=='crudo')&q.fondo.isin(['vecinos100','c3','intensidad'])&(q.estimador=='descontada')],'region fondo b li ls p',3))
if __name__=='__main__':main()
