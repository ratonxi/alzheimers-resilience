from lados import *
from contraste_receptores import permutations_exact
def ados():
 z=edzip()
 v=frame(z,r'/Figure_4/211027_COEN_AT_Study_mastersheet.csv')
 assert v.equals(frame(z,r'/Figure_5/211027_COEN_AT_Study_mastersheet.csv'))
 assert v.Case.nunique()==20 and v.groupby('Case')[['sex','age_at_death','PMI','diagnosis']].nunique().max().max()==1
 v['dx']=v.diagnosis.eq('AD').astype(float)
 v['mujer']=v.sex.eq('f').astype(float)
 v['Dpre']=np.log(v.Density_syph/1.e9);v['Dpost']=np.log(v.Density_psd/1.e9)
 v['B']=v.Dpost-v.Dpre
 v['tau']=np.log(v.Density_t22/1.e9)
 v['logNT']=np.log1p(v.NT)
 v['logDN']=np.log1p(v.DN)
 v['logNFT']=np.log1p(v.NFT)
 v['edad']=v.age_at_death
 q=frame(z,r'/T22pTau231Data.csv')
 q['dx']=q.Diagnosis.eq('AD').astype(float)
 q['Dpre']=np.log(q.SYO_Density/1.e9);q['Dpost']=np.log(q.PSD_Density/1.e9)
 q['B']=q.Dpost-q.Dpre
 q['mujer']=q.Sex.str.lower().eq('f').astype(float)
 q['edad']=q.Age
 assert np.isfinite(q.B).all() and np.isfinite(v.B).all()
 return v,q
def compact(v,g='Case'):
 return v.groupby(g).median(numeric_only=True)
def internal():
 v,q=ados()
 a=compact(v[v.Area==21]);b=compact(v[v.Area==17])
 idx=a.index.intersection(b.index)
 c=a.loc[idx]-b.loc[idx]
 c[['dx','mujer','edad','PMI']]=a.loc[idx,['dx','mujer','edad','PMI']]
 x=compact(q,'BBN')
 gs=[];tests=[]
 for key,u in [('BA21',a),('BA17',b),('BA21-BA17',c),('S4_temporal',x)]:
  ys=['B','Dpre','Dpost']
  if 'tau' in u:ys+=['tau']
  num,ng,pv,bb=permutations_exact(u[ys],u.dx)
  for j,y in enumerate(ys):
   for dx,w in u.groupby('dx'):
    gs.append(dict(serie=key,y=y,dx=dx,n=len(w),mediana=np.exp(w[y].median()),media_log=w[y].mean(),geom=np.exp(w[y].mean())))
   for adj in [[],['mujer','edad','PMI']]:
    if adj and (u[adj].std()==0).any():continue
    rr=regress(u,'dx',y,adj)
    if not adj:assert np.isclose(rr['b'],bb[j])
    tests.append(dict(serie=key,y=y,ajuste=' + '.join(adj) or 'sin',**rr,**scale(rr),p_exacta=pv[j] if not adj else np.nan,permutaciones=num if not adj else np.nan))
 save(gs,'edi_repite_grupos')
 out=pd.DataFrame(tests)
 save(out,'edi_repite')
 print(report(out.loc[(out.ajuste=='sin')],'serie y n cambio cambio_li cambio_ls p p_exacta'))
if __name__=='__main__':internal()
