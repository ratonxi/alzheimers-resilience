from r7_atac_sst import *
from vf_comun import holm,bh
from scipy import stats
from scipy.optimize import linear_sum_assignment
import warnings
STRATA={'IntHigh_ADNC':['High','Intermediate'],'LowNotAD_Control':['Low','Not AD']}
NAMES=['RNA_log1p_CP10k','RNA_detection_frac','ATAC_body_per10k_peaks','ATAC_body_open_frac','ATAC_prom_per10k_peaks']
def save(t,name,out):
 if not isinstance(t,pd.DataFrame):t=pd.DataFrame(t)
 assert not set(['grupo','id','key','Donor ID','sample_id']).intersection(t.columns)
 t.to_csv(out/('r7_sst_'+name+'.tsv'),sep='\t',float_format='%.12g',lineterminator='\n',index=False)
def couple(t,how='greedy'):
 rows=[]
 good=t[(t.VGF.gt(0)==t.SST.gt(0))].copy()
 for (person,r,su),g in good.groupby(['grupo','region','sub'],observed=True):
  a=g.index[g.VGF.gt(0)].values;b=g.index[g.VGF.eq(0)].values
  if len(a)==0 or len(b)==0:continue
  if how=='invertido':a=a[::-1]
  L=np.log10(g.loc[a,['u','g','frag']].to_numpy())
  R=np.log10(g.loc[b,['u','g','frag']].to_numpy())
  D=abs(L[:,None,:]-R[None,:,:])/np.asarray([.12,.10,.18])
  x=np.sqrt((D*D).sum(axis=2))
  ok=D.max(axis=2)<=1.
  if how in ['greedy','invertido']:
   used=set()
   for i in range(len(a)):
    for j in np.argsort(x[i]):
     if j not in used and ok[i,j]:
      used.add(j);rows.append([person,a[i],b[j],x[i,j]])
      break
  else:
   if how=='ajuste_fino':ok=D.max(axis=2)<=.60
   ixs,jxs=linear_sum_assignment(np.where(ok,x,4*(1+len(a))))
   for i,j in zip(ixs,jxs):
    if ok[i,j]:rows.append([person,a[i],b[j],x[i,j]])
 links=pd.DataFrame(rows,columns=['persona','ambas','cero','distancia'])
 links=links[links.groupby('persona').persona.transform('size')>=2].reset_index(drop=True)
 a=t.loc[links.ambas].reset_index(drop=True);b=t.loc[links.cero].reset_index(drop=True)
 assert not links.cero.duplicated().any()and not links.ambas.duplicated().any()
 for k in ['grupo','region','sub','tipo','ad']:assert a[k].equals(b[k])
 assert a.SST.gt(0).all()and a.VGF.gt(0).all()and b.SST.eq(0).all()and b.VGF.eq(0).all()
 return a,b,links
def data(cache):
 t=pd.read_parquet(cache/'sst_amplio.parquet')
 c=pd.read_parquet(cache/'atac_sst.parquet')
 q=t.merge(c,on='key',validate='1:1',how='inner')
 assert q.region.astype('str').eq(q.region_atac.astype('str')).all()
 return q[q.u.between(4000,35000)&q.frag.ge(5000)&q.g.ge(1500)].copy()
def average(a,raw,version):
 g=a.grupo
 def mean(x):
  return x.groupby(g,sort=True).mean().to_numpy()
 def sum0(x):
  return x.groupby(g,sort=True).sum().to_numpy()
 if version=='suma':
  return sum0(raw)*1.e4/sum0(a[['u']])
 x=raw.div(a.u,axis=0)*1.e4
 if version=='doble':return mean(np.log1p(np.log1p(x).div(a.u,axis=0)*1.e4))
 if version=='log':return mean(np.log1p(x))
 if version=='det':return mean(raw.gt(0))
 if version=='umi':return mean(raw)
 if version=='tasa':return mean(x)
 raise ValueError(version)
def panels(a):
 raw=a[MARKS].astype(float)
 for k,v in zip(NAMES[:2]+['RNA_log_correcto','RNA_UMI','RNA_tasa','RNA_suma'],['doble','det','log','umi','tasa','suma']):
  yield k,average(a,raw,v)
 for lab,s in [('cuerpo','body'),('promotor','prom'),('dentro','dentro'),('cercano','cercano')]:
  vals=a[[g+'__'+lab for g in MARKS]].to_numpy(dtype=float)
  for tag,tot in [('per10k_peaks',np.exp(np.log(a.leidos.to_numpy()))),('fragmentos',a.cuenta_total.to_numpy())]:
   v=pd.DataFrame((vals*1.e4)/tot[:,None]).groupby(a.grupo).mean().to_numpy()
   yield 'ATAC_'+s+'_'+tag,v
  if lab=='cuerpo':yield 'ATAC_body_open_frac',pd.DataFrame(vals>0).groupby(a.grupo).mean().to_numpy()
def wilc(x):
 if not (x!=0).any():return 1.
 with warnings.catch_warnings():
  warnings.simplefilter('ignore',RuntimeWarning)
  return float(stats.wilcoxon(x).pvalue)
def taux(y,x):
 ok=x>1.e-12
 return np.divide(y,x,out=np.full_like(x,np.nan,dtype=float),where=ok)
def ci(R):
 a=[]
 for j in range(R.shape[1]):
  x=R[:,j];y=x[np.isfinite(x)]
  a.append((*np.quantile(y,[.025,.975]),len(y))if len(y)>=.975*len(x)else (np.nan,np.nan,len(y)))
 return np.array(a).T
def equivalence(a,b,delta):
 left=b-a*delta;right=a/delta-b
 def test(z):
  s=z.std(axis=0,ddof=1)/np.sqrt(len(z));x=z.mean(axis=0)
  t=np.divide(x,s,out=np.zeros_like(x),where=s>1.e-13)
  return np.where(s>1.e-13,stats.t.sf(t,len(z)-1),1.)
 return np.maximum(test(left),test(right))
def summarize(a,b,st,n,lab,reps):
 m=a.mean(axis=0);q=b.mean(axis=0);diff=q-m
 p=np.array([wilc(v)for v in (b-a).T])
 ratio=taux(q,m)
 boot=taux(reps@b,reps@a)
 l,u,k=ci(boot)
 good=m>1.e-12
 ev=equivalence(a,b,.85);ev2=equivalence(a,b,.8)
 fields=dict(estrato=st,medida=lab,gen=MARKS,n=len(a),parejas=n,ambos=m,cero=q,cambio=diff,ratio=ratio,li=l,ls=u,validas=k,
  p=p,bh=bh(p),p_equiv=ev,holm_equiv=holm(ev),p_equiv_20=ev2,holm_equiv_20=holm(ev2),
  banda85=good&(l>.85)&(u<1/.85),banda80=good&(l>.8)&(u<1.25))
 return pd.DataFrame(fields),boot
def contrasts(first,second,boot1,boot2,lab):
 a,b=first;c,d=second
 double=[((b-a)[:,i],(d-c)[:,i])for i in range(len(MARKS))]
 pv=[]
 for v,u in double:
  if v.var()+u.var()<=1.e-24:pv.append(1.)
  else:pv.append(stats.ttest_ind(v,u,equal_var=False).pvalue)
 point=taux(b.mean(axis=0),a.mean(axis=0))-taux(d.mean(axis=0),c.mean(axis=0))
 lo,hi,k=ci(boot1-boot2)
 return pd.DataFrame(dict(medida=lab,gen=MARKS,delta_ratio=point,li=lo,ls=hi,validas=k,doble_cambio=(b-a).mean(axis=0)-(d-c).mean(axis=0),p=pv,holm=holm(pv)))
def original(out,origin):
 t=pd.read_csv(out/'r7_sst_estimacion.tsv',sep='\t')
 q=pd.read_parquet(origin)
 w=q[q.analysis_section.str.startswith('1B1_')].copy()
 w['estrato']=w.cell_type.str.replace('Sst_Multiome_','',regex=False);w['medida']=w.contrast.str.split('__').str[1]
 w['gen']=w.metric_or_gene
 w['pares_fuente']=w.details.str.extract('pairs=([0-9]+)')[0].astype(int)
 s=w.merge(t,on=['estrato','medida','gen'],validate='1:1')
 assert len(s)==320 and (s.n==s.n_donors).all()and(s.pares_fuente==s.parejas).all()
 rows=[]
 for k,r in s.groupby(['medida','estrato']):
  eq=np.isclose(r.ratio,r.effect_size,atol=.0000501,rtol=0,equal_nan=True)
  da=np.isclose(r.cambio,r.secondary_val,atol=.0000051,rtol=0,equal_nan=True)
  pv=np.isclose(r.p,r.p_value,atol=1.e-7,rtol=0,equal_nan=True)
  rows.append(dict(medida=k[0],estrato=k[1],pruebas=len(r),misma_razon=eq.sum(),mismo_cambio=da.sum(),misma_p=pv.sum(),dif_p=abs(r.p-r.p_value).max()))
 assert (s[['n','n_donors']].nunique()==2).all()
 save(rows,'reproduccion',out)
 print(pd.DataFrame(rows).to_string(index=False),flush=True)
def main(cache,out,B=19999):
 t=data(cache);ans=[];rob=[];delta=[];count=[];allz={};allb={};rng=np.random.default_rng(970137)
 for st,choices in STRATA.items():
  g=t[t.ad.isin(choices)]
  for how in ['greedy','invertido','optimo','ajuste_fino','sin_fallos']:
   a,b,links=couple(g[~g.falla]if how=='sin_fallos' else g,how)
   n=a.grupo.nunique();info=dict(estrato=st,modo=how,pares=len(links),donantes=n,dist_media=links.distancia.mean(),cero_umi=b.u.mean(),ambos_umi=a.u.mean(),cero_g=b.g.mean(),ambos_g=a.g.mean(),cero_frag=b.frag.mean(),ambos_frag=a.frag.mean())
   count.append(dict(**info,**a.region.astype(str).value_counts().to_dict()))
   for lab,k in [('RNA_log_correcto','log'),('RNA_suma','suma'),('RNA_detection_frac','det')]:
    x=average(a,a[MARKS].astype(float),k);y=average(b,b[MARKS].astype(float),k)
    rob.append(pd.DataFrame(dict(estrato=st,modo=how,medida=lab,gen=MARKS,parejas=len(links),n=n,ambos=x.mean(axis=0),cero=y.mean(axis=0),ratio=taux(y.mean(axis=0),x.mean(axis=0)),delta=(y-x).mean(axis=0))))
   if how!='greedy':continue
   reps=rng.multinomial(n,[1/n]*n,size=B)/n
   print(st,n,len(a),a.region.value_counts().loc[lambda s:s>0].to_dict(),flush=True)
   for (lab,x),(key,y) in zip(panels(a),panels(b)):
    assert lab==key and len(x)==len(y)==n
    result,boot=summarize(x,y,st,len(a),lab,reps)
    ans.append(result);allz[st,lab]=x,y;allb[st,lab]=boot
 for lab in dict.fromkeys(i for st,i in allz):
  delta.append(contrasts(*[allz[st,lab]for st in STRATA],*[allb[st,lab] for st in STRATA],lab))
 for z,name in [(ans,'estimacion'),(rob,'orden'),(delta,'interaccion')]:save(pd.concat(z,ignore_index=True),name,out)
 save(pd.DataFrame(count).fillna(0),'emparejamiento',out)
if __name__=='__main__':
 from origenes import C,R
 main(C/'r7_auditoria',R)
 original(R,C.parents[1]/'results/vcell_r7/r7_dcv_biogenesis_processing_transport.parquet')
