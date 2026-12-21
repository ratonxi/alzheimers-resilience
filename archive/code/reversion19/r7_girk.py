from r7_sstr_contraste import store
import numpy as np,pandas as pd
def run(folder,out):
 names=['SSTR1','SSTR2','SSTR4','GABBR1','GABBR2','KCNJ3','KCNJ5','KCNJ6','KCNJ9','CCKAR','CCKBR','SSTR3','CORT']
 t=pd.read_parquet(folder/'mtg_sstr.parquet',columns=names+['u','tipo','clase','grupo','ad','falla','referencia','total'])
 assert np.array_equal(t.total,t.u)
 a=t.loc[~t.falla].reset_index(drop=True)
 z=a[names].gt(0)
 g=z.GABBR1&z.GABBR2
 kk={'GIRK2':z.KCNJ6,'GIRK1_y_2':z.KCNJ3&z.KCNJ6,'alguna':z[['KCNJ3','KCNJ5','KCNJ6','KCNJ9']].any(axis=1),'sin_condicion':np.ones(len(z),bool)}
 vars={e:z[e]for e in names}
 groups={}
 for tag,k in kk.items():
  for lab in ['SSTR2','SSTR4','SSTR1']:
   h=z[lab]&k
   vars[lab+'_'+tag]=h
   vars[lab+'_ambos_'+tag]=h&g
   vars[lab+'_R1_'+tag]=h&z.GABBR1
   vars[lab+'_R2_'+tag]=h&z.GABBR2
   vars['GABBR_'+tag]=g&k
   for ref,u in [('SSTR',lab+'_'+tag),('ambos_GABBR','GABBR_'+tag)]:
    groups[lab+'_ambos_'+tag+'_'+ref]=(lab+'_ambos_'+tag,u,tag,ref,lab)
 v=pd.DataFrame(vars)
 v['n']=True
 rows=[];cond=[]
 for ab in [0,4000,10000]:
  ok=a.u.ge(ab)
  for tt in ['total','10Xv3.1','10xMulti']:
   for ad in (['todas','IntHigh','NotLow']if ab==4000 else ['todas']):
    use=ok if tt=='total'else ok&a.tipo.eq(tt)
    if ad!='todas':
     use=use&a.ad.isin(['High','Intermediate']if ad=='IntHigh'else ['Not AD','Low'])
    cols=['clase','grupo']
    x=v[use].groupby([a.loc[use,k]for k in cols],observed=True).sum()
    for cl,b in x.groupby(level='clase',observed=True):
     w=b[b.n.ge(3)]
     if len(w)<3:continue
     hdr=dict(umbral=ab,tecnica=tt,adnc=ad,clase=cl)
     r=w.div(w.n,axis=0)*100
     for g0 in list(vars):
      rows.append(dict(**hdr,lectura=g0,personas=len(w),nucleos=w.n.sum(),n_lectura=w[g0].sum(),media_pct=r[g0].mean(),mediana_pct=r[g0].median()))
     for key,(num,den,tag,ref,lab)in groups.items():
      xx=w[w[den]>0]
      if len(xx)<3:continue
      z0=100*xx[num]/xx[den]
      cond.append(dict(**hdr,gen=lab,subunidad=tag,condicion=ref,personas=len(xx),n_condicion=xx[den].sum(),n_conjunto=xx[num].sum(),media_pct=z0.mean(),mediana_pct=z0.median(),p25=z0.quantile(.25),p75=z0.quantile(.75),total_pct=100*xx[num].sum()/xx[den].sum()))
 store(rows,'girk',out);store(cond,'girk_condicional',out)
 print(len(rows),len(cond),a.ad.value_counts().to_dict(),flush=True)
if __name__=='__main__':
 from origenes import C,R
 run(C/'r7_auditoria',R)
