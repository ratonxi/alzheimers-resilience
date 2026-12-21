from r6_somas_cruce import *
from math import comb as nchoose
from r6_somas_4757 import data as orig_chip
RSET=['RSRP1','RMDN2','LONP1','NRXN3','NDRG4','TBCB','DDN','SMAP2']
RL='RSRP1_LONP1';NR='NRXN3_otras'
REXTRA=['TIA1','TIA1L','HNRNPA2B1','HNRNPA1','RBFOX3','SFPQ','PPIB','SRSF1','SRSF2','SRSF3','SRSF5','SRSF6','SRSF7','SRSF10','SON','SRRM2','HNRNPK','FUS','TARDBP','MAPT','NUP98','G3BP1','PCBP1','PQBP1','DYNLL1','PSMA1','TUBB3','CYP1B1','NRXN1','NRXN2','VGF','RPH3A','MAP1B','NRN1','SCG2','NEFL','HES4','MID1IP1','NPTXR','SYN1','SYP','RAB3A','COX4I1','ATP5F1B','PARK7','NDUFS8','NPTX2','SARM1','NAMPT','NMNAT2','NMNAT1','HSPD1','HSPA9','NOCT','MACROD1','CLPP','HSP90AA1','DNAJB1','SATB2','TUBB','LAMP5','RBFOX1','ACTB','NCL','NPM1','SOD2','NMNAT3']
NOBJ=RSET+[RL,NR]
def scores8(x,more=True):
 y=x[x.columns.intersection(RSET+(REXTRA if more else []))].copy()
 if {RSET[0],RSET[2]}<=set(x):y[RL]=x.RSRP1-x.LONP1
 if set(ALLNR)<=set(x):y[NR]=x.NRXN3-.5*x.NRXN1-.5*x.NRXN2
 return y
def calibrate(v):
 a,b,c=v
 idx=a.columns.intersection(b.columns).intersection(c.columns)
 p=np.vstack([q[idx].to_numpy()for q in v])
 signed=(p>1.e-10).sum(axis=0);rev=(p< -1.e-10).sum(axis=0)
 n=rev+signed
 den=np.maximum(n,1)
 pv=2*binom.sf(np.maximum(signed,rev)-1,n,.5)
 p_con=np.stack([2*binom.cdf(np.minimum((w[idx]>1.e-10).sum(axis=0),(w[idx]< -1.e-10).sum(axis=0)),(w[idx].abs()>1.e-10).sum(axis=0),.5)for w in v])
 q=pd.DataFrame(dict(senal=idx,n=n,positivos=signed,negativos=rev,signos=np.maximum(signed,rev),p_signo=np.minimum(1,pv),p_conj_signos=np.minimum(1.,p_con.max(0))))
 q['holm_signos']=holm(q.p_signo);q['q_signos']=bh(q.p_signo)
 q['holm_conj_signos']=holm(q.p_conj_signos)
 return q
def check():
 u=[get(j,tag)[0]for j,tag in zip(LOCI,CORE)]
 full=calibrate(u)
 sub,_=joint();r=calibrate(sub)
 ind=tab('r6_somas_cruce')
 assert set(r.senal)==set(ind.gen)
 a=ind.rename(columns={'gen':'senal'}).merge(r,validate='1:1')
 allg=len(full);print('ampliada',allg,flush=True)
 a['holm_todo']=np.minimum(1.,a.p_signo*allg)
 a['global_todo']=np.minimum(1.,a.p_global_fijo*8*allg)
 a['conj_todo']=np.minimum(1.,a.p_conj*allg)
 a['mismo_signo']=a.patron.isin(['+++','---'])
 save(a[['senal','n','positivos','negativos','signos','p_signo','holm_signos','q_signos','p_conj_signos','holm_conj_signos','holm_todo','global_todo','conj_todo','mismo_signo']],'r6_rsrp_signos')
 save(full,'r6_rsrp_amplio')
 print(report(a.nsmallest(5,'p_signo'),'senal patron n positivos negativos p_signo holm_signos holm_todo global_todo p_conj',9))
 print(report(full.nsmallest(5,'p_signo'),'senal n positivos negativos p_signo holm_signos holm_conj_signos',9))
 rows=[]
 for nchosen in range(0,7):
  count=28-nchosen
  tail=min(1.,2.*(1+count)*.5**count)
  rows.append(dict(excluidos=nchosen,restan=count,favor=count-1,p=tail,bonf=tail*len(sub[0].columns),familia_amplia=tail*len(full)))
 save(rows,'r6_rsrp_solape')
 out=[];tab0=[]
 for site in LOCI:
  for path in sorted((NUEVO/'cruce').glob(site+'_*.npz')):
   k=path.stem[len(site)+1:];m,o=get(site,k)
   y=scores8(m)
   t=calc(y).reset_index(names='senal')
   if k=='rango':t['delta']=np.nan
   out.append(t.assign(serie=site,modo=k,principal=k==CORE[LOCI.index(site)]))
   for j in [0.,.01,.02,.05,.10,.20,.25,.5]:
    if k=='rango':continue
    for g in NOBJ:
     z=y[g].to_numpy()
     tab0.append(dict(serie=site,modo=k,senal=g,umbral=j,n=len(z),negativos=int((z< -j-1e-10).sum()),positivos=int((z>j+1e-10).sum()),media=z.mean(),mediana=np.median(z),desv=z.std(ddof=1)))
 f=pd.concat(out,ignore_index=True);save(f,'r6_rsrp_pruebas');save(tab0,'r6_rsrp_umbral')
 print(report(f[f.senal.eq('RSRP1')],'serie modo n b delta fneg p',4))
 print(report(f[f.senal.eq(RL)&f.principal],'serie modo n b delta fneg p',4))
def chips():
 x,g=orig_chip()
 w=g.gen.isin(RSET+['NRXN1','NRXN2'])
 out=[]
 for k in ['cuantil','log','centro','rango']:
  v=normal(np.log2(x),k)[w]
  a,b=paired(v);d=calc(a-b);d['modo']=k
  d['gen']=g.gen.loc[d.index]
  d['mediana']=x.loc[d.index].median(axis=1)
  d['id_ncbi']=g.loc[d.index,'Gene ID']
  d['unico']=g.loc[d.index,'unico']
  if k=='rango':d['delta']=np.nan
  out.append(d.reset_index(names='sonda'))
 dd=pd.concat(out,ignore_index=True);save(dd,'r6_rsrp_sondas')
 print(report(dd[dd.gen.isin(['RSRP1','RMDN2','LONP1'])&dd.modo.eq('cuantil')],'gen sonda mediana delta fneg p',4))
if __name__=='__main__':check();chips()
