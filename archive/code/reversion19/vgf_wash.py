from uw_n2 import *
from vgf_funcion import TARGETS
from vgf_fuente import fasta
from scipy.special import comb
from scipy.optimize import least_squares
G_UW=['VGF','SCG2','NPTXR','NPTX1','PTPRN','CHGB','SCG5','CHGA','SCG3','NRN1','RPH3A','CPE','SST']
def collect(reg):
 d,x,w=merged(reg)
 d=d.copy()
 ref=w.set_index('uniprot').nombre
 for gene in G_UW:
  if TARGETS[gene] in ref:d[gene]=x[ref[TARGETS[gene]]]
 d['vg']=d.VGF-d.SCG2
 d['vg_pre']=d.VGF-d.PRE
 d['vg_nr']=d.VGF-d.NRN1
 d['vg_npx']=d.VGF-d.NPTXR
 d['rna']=d.NRN1-d.PRE
 return d
def ucost(reg):
 d=collect(reg)
 f=d[d.alta].copy()
 g=f.groupby('rad')
 meta=[];part=[]
 for k in ['edad','mujer','bcat','cerad','APP17','TauSeg','cohorte','pmi','NRN1','VGF','SCG2','vg','PRE','NPTXR']:
  a=f.loc[f.rad.eq(1),k].dropna();b=f.loc[f.rad.eq(0),k].dropna()
  if not min(len(a),len(b)):continue
  low=max(a.min(),b.min());up=min(a.max(),b.max())
  meta.append(dict(area=reg,variable=k,n1=len(a),n0=len(b),media1=a.mean(),media0=b.mean(),
     med1=a.median(),med0=b.median(),sd1=a.std(),sd0=b.std(),solape1=a.between(low,up).sum(),solape0=b.between(low,up).sum(),
     dif=a.mean()-b.mean(),rango=stats.mannwhitneyu(a,b).statistic/len(a)/len(b),p_mw=stats.mannwhitneyu(a,b).pvalue))
 ff=pd.get_dummies(f.lote,drop_first=True,dtype=float,prefix='l')
 f=f.join(ff)
 grid=list(allmodels(d))
 core=['edad','mujer','APP17','TauSeg']
 c1=(g[core].min().max());c2=(g[core].max().min().min())
 sub=pd.Series(True,index=f.index)
 for v in ['edad','APP17','TauSeg']:
  sub&=f[v].between(g[v].min().max(),g[v].max().min())
 grid+= [('lote',f,list(ff)),('lote_local',f,list(ff)+core),('todas',f,core+['cerad','bcat','cohorte']+list(ff)),
         ('origen',f,['cohorte']),('solape',f[sub],[]),('solape_local',f[sub],core),
         ('PMI',f,core+['pmi']),('B3_edad',f[f.bcat.eq(3)],['edad','mujer']),
         ('ACT_edad',f[f.cohorte.eq(1)],['edad','mujer']),('NRN1',f,core+['NRN1','PRE']),('dado_SCG2',f,core+['SCG2'])]
 for name,t,a in grid:
  for k in ['VGF','SCG2','vg','PRE','NRN1','NPTXR','vg_pre','vg_npx','vg_nr']:
   if k in a or ('SCG2' in a and k=='vg') or ('NRN1' in a and k=='vg_nr'):continue
   u=t[[k,'rad']+a].dropna()
   if len(u)<len(a)+6 or u.rad.nunique()<2 or u.rad.value_counts().min()<2:continue
   r=effect(u,k,a)
   if r is None:continue
   q=effect(u.rank().assign(rad=u.rad),k,a)
   if q:r.update(r_rangos=q['r'],p_rangos=q['p'])
   W=matrix(u,a)
   X=np.c_[W,u.rad]
   y=u[k].to_numpy()
   b=np.linalg.pinv(X)@y
   scale0=np.median(abs(y-X@b))/.67449
   if scale0>1.e-9:
    c=least_squares(lambda m:X@m-y,b,loss='huber',f_scale=1.345*scale0,gtol=1.e-9).x
    r['huber']=c[-1]
    r['pct_huber']=100*np.expm1(c[-1]*np.log(2))
   part.append(dict(area=reg,modelo=name,senal=k,**r))
 return meta,part
def peptide_table(reg):
 d=collect(reg)
 p=C/('uw_'+REGIONS[reg]+'-pepGrp.batchadj.csv')
 a=pd.read_csv(p,index_col=0)
 tbl=book()[list(REGIONS).index(reg)]
 ids=pd.DataFrame(tbl[1:],columns=tbl[0])['Sample Label']
 raw,signals,q,qidx=l2(reg)
 rows=[];vals={};qc=[];rawvals={};alt={}
 q_std=[]
 for mask in [qidx,~qidx]:
  arr=q[:,mask]-np.nanmedian(q[:,mask],axis=0)
  q_std.append((arr,np.isfinite(arr).all(axis=1),np.nanstd(arr,axis=1,ddof=1)))
 for g in G_UW:
  if g not in d:continue
  ac=TARGETS[g]
  m=a[a.index.str.contains(r'\|'+ac+r'\|')&~a.index.str.contains(', ')]
  seq=fasta((g,ac))[1]
  assert seq
  for v in m.index:
   key=re.sub(r'\[.+?\]','',v.split(' @ ')[0])
   loc=seq.find(key)
   if loc<0:continue
   lab=g+'_'+str(loc+1)+'_'+str(loc+len(key))
   if lab in vals:continue
   sig=m.loc[v,ids].astype(float).reset_index(drop=True).replace(0,np.nan)
   vals[lab]=sig
   yi=raw[raw.prot.eq(ac)&raw.secuencia.eq(key)].index
   record=dict(region=reg,senal=lab,gen=g,inicio=loc+1,fin=loc+len(key),aa=len(key),n0=sig[d.grupo=='ADD'].count(),n1=sig[d.rad.eq(1)].count(),
      r_proteina=sig[d.alta].corr(d.loc[d.alta,g]) if sig[d.alta].count()>3 else None,n=sig[d.alta].count(),total=d.alta.sum(),nivel2=int(len(yi)==1))
   rows.append(record)
   if len(yi)!=1:continue
   j=yi.item()
   rawvals[lab]=pd.Series(signals[j])
   record.update(r_ajuste=sig.corr(rawvals[lab]) if sig.count()>3 else None,
      coincidencias=(sig.isna()==rawvals[lab].isna()).sum(),muestras=len(sig))
   for name,(u,ok,sd) in zip(['interna','externa'],q_std):
    similar=ok&(raw.np>=2)&(raw.missing<=1)&(abs(raw.abundancia-raw.abundancia[j])<.5)
    z=sd[similar]
    qc.append(dict(area=reg,senal=lab,gen=g,tipo=name,n=u.shape[1],presentes=np.isfinite(u[j]).sum(),sd=sd[j],comparadores=len(z),
       media=np.median(z) if len(z) else None,percentil=np.mean(z<=sd[j]) if len(z) and np.isfinite(sd[j]) else None))
 return d,pd.DataFrame(vals),pd.DataFrame(rawvals),pd.DataFrame(rows),qc
def aggregate(m,x,d,g):
 mask=m.gen.eq(g)&m.senal.isin(x.columns)
 cand=m[mask&m.n.eq(m.total)].sort_values(['fin','inicio'],ascending=[True,False])
 keep=[];end=-1
 for z in cand.itertuples():
  if z.inicio>end and x.loc[d.alta,z.senal].notna().all():
   keep.append(z.senal);end=z.fin
 if not keep:return [],None
 # Log peptide intensities on the same within-assay scale. Subtract the median for a peptide-specific baseline.
 v=x[keep].sub(x.loc[d.alta,keep].median(axis=0),axis=1)
 return keep,v.mean(axis=1,skipna=False)
def test_series(reg):
 d,x,raw,m,q=peptide_table(reg)
 f=d[d.alta].copy()
 core=['edad','mujer','APP17','TauSeg']
 lot=pd.get_dummies(f.lote,prefix='L',drop_first=True,dtype=float)
 f=f.join(lot)
 out=[];pan=[];sensitivity=[]
 for tech,z in [('nivel3A',x),('nivel2',raw)]:
  selected={}
  p=f.copy()
  for g in G_UW:
   keys,y=aggregate(m,z,d,g)
   pan.append(dict(region=reg,tecnica=tech,gen=g,n=len(keys),segmentos=','.join(keys),r=y[d.alta].corr(d.loc[d.alta,g]) if keys else None))
   if not keys:continue
   p['media_'+g]=y
   selected[g]=keys
  for lab in ['media_VGF','media_SCG2']:
   if lab not in p:p[lab]=np.nan
  p['media_vg']=p.media_VGF-p.media_SCG2
  for key in ['no','si']:
   if key=='si' and tech=='nivel3A':continue
   a=core+(list(lot) if key=='si' else [])
   for name in ['media_VGF','media_SCG2','media_vg','vg','VGF','SCG2','media_NPTXR']:
    if name not in p or p[name].count()<12:continue
    r=effect(p,name,a)
    if r:sensitivity.append(dict(region=reg,ajuste_lote=key,tecnica=tech,senal=name,**r))
   for g,other in [('VGF','SCG2'),('SCG2','VGF'),('NPTXR','NPTX1'),('NPTX1','NPTXR')]:
    p['refmedia']=p.get('media_'+other,np.nan)
    for k in m.loc[m.gen.eq(g),'senal']:
     if k not in z:continue
     for ref in ['ninguna','cruzada','misma','propia']:
      if ref=='ninguna':comp=0.
      elif ref=='cruzada':comp=p.refmedia
      elif ref=='propia':comp=p[g]
      else:
       lo,hi=map(int,k.split('_')[-2:])
       others=m.loc[m.senal.isin(selected.get(g,[]))&((m.inicio>hi)|(m.fin<lo)),'senal']
       if others.empty:continue
       comp=z[others].mean(axis=1,skipna=False)
      p['val']=z[k]-comp
      if p.val.count()<14 or p.dropna(subset=['val']).rad.nunique()<2:continue
      r=effect(p,'val',a)
      if r:out.append(dict(region=reg,tecnica=tech,ajuste_lote=key,gen=g,senal=k,referencia=ref,elegida=int(k in selected.get(g,[])),**r))
 return out,pan,q,m,sensitivity
def main():
 t=[];s=[];rows=[];pans=[];qc=[];segments=[];sensitive=[]
 for reg in REGIONS:
  a,b=ucost(reg);t+=a;s+=b
  x,p,q,m,v=test_series(reg);rows+=x;pans+=p;qc+=q;segments.append(m);sensitive+=v
  print(reg,len(s),len(rows),flush=True)
 g=pd.DataFrame(rows)
 for c,gg in g.groupby(['tecnica','ajuste_lote','gen','referencia']):
  g.loc[gg.index,'holm']=holm(gg.p)
  g.loc[gg.index,'bh']=bh(gg.p)
 g['holm_todo']=holm(g.p)
 z=pd.DataFrame(s);v=pd.DataFrame(sensitive);u=pd.DataFrame(t)
 for tag,x in [('grupo',u),('modelos',z),('partes',g),('panel',pans),('tecnico',qc),('segmentos',pd.concat(segments,ignore_index=True)),('repite',v)]:save(x,'vgf_uw_'+tag)
 aa=tab('vgf_funcion_principal').set_index('area')
 for reg in REGIONS:
  b=z.query("area==@reg and modelo=='local' and senal=='vg'").iloc[0]
  assert np.allclose([b.b,b.se,b.p],aa.loc[reg,['b','se','p']].astype(float))
 print(report(z.query("area=='HIPP' and senal=='vg'"),'modelo n1 n0 cambio cambio_li cambio_ls r p p_rangos pct_huber omite_min omite_max',4))
 print(report(v[v.senal.eq('media_vg')],'region tecnica ajuste_lote n cambio cambio_li cambio_ls p',4))
 print(report(g.query("region=='HIPP' and tecnica=='nivel3A' and gen=='VGF' and referencia in ['cruzada','misma']"),'senal referencia n cambio r p holm holm_todo',5))
if __name__=='__main__':main()
