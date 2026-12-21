"""Receptores. Tablas agregadas con unidad biológica en cada persona."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from vf_comun import holm
TARGET='SSTR1 SSTR2 SSTR3 SSTR4 SSTR5 C3AR1 NTRK2 RPH3A CADPS CADPS2 PCSK1 PCSK2 CPE CAP2 DDIT3 LONP1 VGF SCG2 SCG3 SST CCK CCKBR CCKAR GABBR1 GABBR2 GABRA1 GABRA2 GABRA5 KCNJ3 KCNJ5 KCNJ6 KCNJ9'.split()
MARK=['SSTR1','SSTR2','SSTR3','SSTR4','SSTR5']
OVER='AL049651.2'
TRI=['Lamp5','Lamp5 Lhx6','Vip']
L23='L2/3 IT'
def store(z,name,out):
 if not isinstance(z,pd.DataFrame):z=pd.DataFrame(z)
 assert not set(['grupo','id','key','Donor ID','sample_id']).intersection(z.columns)
 z.to_csv(out/('r7_sstr_'+name+'.tsv'),sep='\t',float_format='%.11g',lineterminator='\n',index=False)
def pair(y,sq=1):
 a=y[np.isfinite(y)]
 n=int((a!=0).sum());k=int((a>0).sum())
 return dict(donantes=len(a),a_favor=k,en_contra=n-k,empate=len(a)-n,delta=np.mean(a)*sq if len(a)else np.nan,p=stats.binomtest(k,n).pvalue if n else 1.)
def signal(d,keys,gg,nmin=3):
 w=d[keys+['u']+gg].copy()
 z=w[keys]
 for label,f in [('cuenta',w[gg]),('positivo',w[gg].gt(0)),('doble',w[gg].ge(2))]:
  block=f.groupby([z[k]for k in keys],observed=True).sum()
  if label=='cuenta':cnt=block
  if label=='positivo':pos=block.astype(np.int64)
  if label=='doble':two=block.astype(np.int64)
 base=w.groupby(keys,observed=True).u.agg(['size','sum'])
 n=base['size'];tot=base['sum']
 mask=n.ge(nmin)
 assert cnt.index.equals(base.index)and pos.index.equals(base.index)
 return n[mask],tot[mask],cnt[mask],pos[mask],two[mask]
def mtg(t,out):
 assert not t.referencia.any()and t.aceptada.all()
 assert len(t)==1178694 and np.array_equal(t.total,t.u)
 rows=[];contr=[];sup=[]
 for cohort in ['equipo','validos']:
  base=t[~t.falla]if cohort=='validos'else t
  for cut in [0,4000,10000]:
   z=base[base.u.ge(cut)]
   for typ in ['total','10Xv3.1','10xMulti']:
    y=z[z.tipo.eq(typ)]if typ!='total'else z
    keys=['clase','grupo']
    n,u,c,p,d=signal(y,keys,TARGET)
    for k,j in n.groupby(level=0,observed=True):
     x=p.loc[j.index];total=c.loc[j.index];double=d.loc[j.index];uq=u.loc[j.index]
     q=x.div(j,axis=0)*100
     rows.append(pd.DataFrame(dict(inclusion=cohort,tecnica=typ,corte=cut,clase=k,gen=TARGET,personas=len(j),nucleos=int(j.sum()),
       UMI=int(uq.sum()),personas_1=x.gt(0).sum().values,personas_2=x.gt(1).sum().values,personas_1_doble=double.gt(0).sum().values,
       senal=x.sum().values,nucleos_doble=double.sum().values,moleculas=total.sum().values,media_pct=q.mean().values,
       mediana_pct=q.median().values,cpm=1.e6*total.sum().values/uq.sum(),media_cpm=1.e6*total.div(uq,axis=0).mean().values)))
    for k in ['SSTR2','SSTR4','SSTR1']:
     for lab,a,mult in [('deteccion',p[k]/n,100),('por_millon',c[k]/u,1.e6)]:
      wide=a.unstack('clase')
      for cl in wide.columns:
       if cl==L23:continue
       ix=wide[[L23,cl]].dropna()
       if len(ix)<3:continue
       v=pair(ix[cl]-ix[L23],mult)
       contr.append(dict(inclusion=cohort,tecnica=typ,corte=cut,clase=cl,gen=k,escala=lab,vs=L23,**v))
    if cohort=='validos'and cut==4000 and typ!='total':
     n,u,c,p,d=signal(y,['clase','sub','grupo'],MARK)
     for (cl,sub),j in n.groupby(level=[0,1],observed=True):
      if len(j)<3:continue
      x=p.loc[j.index];total=c.loc[j.index];uq=u.loc[j.index]
      q=x.div(j,axis=0)*100
      sup.append(pd.DataFrame(dict(tecnica=typ,corte=cut,clase=cl,subtipo=sub,gen=MARK,personas=len(j),nucleos=int(j.sum()),
       UMI=int(uq.sum()),personas_1=x.gt(0).sum().values,personas_2=x.gt(1).sum().values,senal=x.sum().values,moleculas=total.sum().values,
       media_pct=q.mean().values,cpm=1.e6*total.sum().values/uq.sum())))
  print('Núcleos',cohort,len(base),flush=True)
 a=pd.concat(rows,ignore_index=True);b=pd.DataFrame(contr)
 b['holm']=b.groupby(['inclusion','tecnica','corte','gen','escala']).p.transform(holm)
 store(a,'mtg',out);store(b,'mtg_pares',out);store(pd.concat(sup,ignore_index=True),'mtg_subtipos',out)
def regional(t,out):
 obs=t[~t.falla].copy()
 assert t.grupo.nunique()==84 and t.n.sum()==6013346
 genes=MARK+[OVER,'AL049651.1','THBD','CD93','CCKAR','CCKBR','KCNJ3','KCNJ6','KCNJ9','GABBR1','GABBR2','NTRK2']
 basic=['n','u']+genes
 st=[]
 for key in [['clase'],['clase','region','tipo'],['clase','sub']]:
  stat=obs.groupby(key)[basic].sum()
  stat['personas']=obs.groupby(key).grupo.nunique()
  for g in genes:stat[g+'_cpm']=1.e6*stat[g]/stat.u
  st.append(stat.reset_index())
 ful=pd.concat(st,ignore_index=True);store(ful,'zonas',out)
 p=[]
 for keys in [['clase'],['clase','sub'],['region','tipo','clase'],['region','tipo','clase','sub']]:
  a=obs.groupby(keys)[basic].sum()
  for nm,q in [('todo',a),('abundante',a[a.u.ge(1.e8)])]:
   x=q[genes].div(q.u,axis=0)
   for g in genes:
    p.append(dict(unidad='/'.join(keys),filtro=nm,gen=g,n=len(x),senal=x[g].gt(0).sum(),spearman=x.SSTR4.corr(x[g],method='spearman'),pearson=x.SSTR4.corr(x[g])))
 store(p,'correlacion',out)
 neurons=obs[obs.neurona.str.startswith('Neuronal')]
 methods=[]
 for (region,typ),sub in neurons.groupby(['region','tipo']):
  rs=sub.groupby(['grupo','clase'])[basic].sum()
  for group,label in [(TRI,'tres')]+[([k],k)for k in TRI+['Sub-CA1','L5 ET','L5 IT','L5/6 NP','Sst','Pvalb']]:
   side=rs.index.get_level_values('clase')
   a=rs[side.isin(group)].groupby(level=0).sum()
   if a.empty:continue
   for ref,k in [('resto',~side.isin(group)),(L23,side==L23)]:
    b=rs[k].groupby(level=0).sum()
    ids=a.index.intersection(b.index)
    if len(ids)<3:continue
    for g,den in [(g,'u')for g in ['SSTR4','SSTR2','SSTR1','SSTR3','SSTR5',OVER]]+[('SSTR4','ambos')]:
     aa=a.loc[ids];bb=b.loc[ids]
     if den=='ambos':
      da=aa[OVER]+aa[g];db=bb[OVER]+bb[g];s=100.
     else:
      da=aa.u;db=bb.u;s=1.e6
     # Al comparar signos solo cuentan denominadores positivos. La razón de sumas incluye ceros.
     ix=da.gt(0)&db.gt(0)
     v=pair((aa.loc[ix,g]/da[ix])-(bb.loc[ix,g]/db[ix]),s)
     ca=aa[g].sum();cb=bb[g].sum();na=da.sum();nb=db.sum()
     methods.append(dict(zona=region,tecnica=typ,gen=g,grupos=label,vs=ref,denominador=den,pares=len(ids),n_a=aa.n.sum(),n_b=bb.n.sum(),
       a=ca,b=cb,total_a=na,total_b=nb,prop_a=ca*s/na if na else np.nan,prop_b=cb*s/nb if nb else np.nan,
       razon=(float(ca)/na)/(float(cb)/nb)if cb and na and nb else np.nan,**v))
 u=pd.DataFrame(methods)
 u['holm_regiones']=u.groupby(['gen','grupos','vs','denominador']).p.transform(holm)
 store(u,'pares_regiones',out)
def external(h,out):
 h=h.copy()
 h.columns=['en','gen','region','cluster','clase','raw','ncpm','tipo','n','ok']
 assert h.gen.nunique()==218 and h.cluster.nunique()>1
 use=['SSTR1','SSTR2','SSTR3','SSTR4','SSTR5','LAMP5','LHX6','VIP','PVALB','GAD1','SST','CALB2','RELN','GAD2','SLC17A7','PAX6','GABBR2','KCNJ3','KCNJ6','KCNJ9']
 v=h[h.gen.isin(use)]
 z=v.groupby(['gen','region','clase','ok']).agg(n=('n','sum'),clusters=('cluster','size'),lecturas=('raw','sum'),media=('ncpm','mean')).reset_index()
 store(z,'hpa_regiones',out)
 x=v.pivot(index=['region','clase','cluster','n','ok'],columns='gen',values='raw').reset_index()
 assert len(x)==832
 store(x,'hpa_grupos',out)
if __name__=='__main__':
 from origenes import C,R
 f=C/'r7_auditoria'
 external(pd.read_parquet(f/'hpa.parquet'),R)
 regional(pd.read_parquet(f/'regiones_vecinos.parquet'),R)
 mtg(pd.read_parquet(f/'mtg_sstr.parquet'),R)
