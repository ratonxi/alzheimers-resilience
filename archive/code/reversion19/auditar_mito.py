"""Aggregate independent cross-check of Johnson 2022 S2/7, MitoCarta 3 and Mandal 2026 SD1.
Usage: python auditar_mito.py data [--download] --output result.json [--table bridge.tsv]
Requires NumPy, pandas, SciPy, python-calamine. Use Python >=3.10 without -O.
All inputs are public research tables. No subject-level output.
"""
import argparse, csv, hashlib, json, os, re, time, urllib.request, gc
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats, special, optimize
from python_calamine import CalamineWorkbook
URLS=[
 ('https://pmc-oa-opendata.s3.amazonaws.com/PMC8825285.1/41593_2021_999_MOESM3_ESM.xlsx','18d1328f7a8656f08b7c8df15a73fa1c2b560c215e9694d8f2839c38684745cb',227620855),
 ('https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitocarta3.0.xls','ac297e10b3e3d07715f22ac72edd4a1e89a9ec6e2208c1b94bdcd7b95906ddcd',10196992),
 ('https://pmc-oa-opendata.s3.amazonaws.com/PMC13594174.1/42003_2026_10474_MOESM4_ESM.xlsx','7ce230fb924e93f27ff9ee35b402efb62759e5f4f20a829ab44c55ac75d6518e',1088053),
 ('https://pmc-oa-opendata.s3.amazonaws.com/PMC10233303.1/mmc11.xlsx','36e5117ba53aa55891c0d1addbafd2b7dc403763c038b184fe0311bcd0406c03',37871017)]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def get(folder,i,download):
 url,h,n=URLS[i]
 p=folder/url.split('/')[-1]
 if i==2 and not p.exists() and (folder/('PMC13594174__'+p.name)).exists():
  p=folder/('PMC13594174__'+p.name)
 if not p.exists() and download:
  folder.mkdir(parents=True,exist_ok=True)
  partial=p.with_name(p.name+'_'+str(os.getpid())+'.tmp')
  for trial in range(4):
   try:
    with urllib.request.urlopen(url,timeout=180) as r,partial.open('wb') as f:
     for block in iter(lambda:r.read(1024**2),b''):
      if f.tell()+len(block)>n:raise ValueError('Check file version')
      f.write(block)
    if partial.stat().st_size!=n or sha(partial)!=h:raise OSError('File length/checksum differs')
    partial.replace(p);break
   except OSError:
    if trial==3:raise
    time.sleep(2**trial)
 if p.stat().st_size!=n or sha(p)!=h:raise ValueError('Source file differs: '+p.name)
 return p
def sheet(p,i):
 with CalamineWorkbook.from_path(str(p)) as w:return w.get_sheet_by_index(i).to_python()
def articles(p,j,k):
 # SD1 is separated into two groups, each with a header. Only numeric contrasts count.
 a=sheet(k,0)
 published=pd.DataFrame(a[2:],columns=a[1])
 published=published[pd.to_numeric(published.logFC,errors='coerce').notna()].set_index('protein').astype(float)
 assert len(published)==836 and published.index.is_unique
 a=sheet(j,1)
 mt=pd.DataFrame(a[1:],columns=a[0]).set_index('Symbol')
 assert mt.index.is_unique and len(mt)==1136
 a=sheet(p,7)
 markers=pd.DataFrame(a[3:],columns=a[2]).replace('',np.nan)
 assert markers.shape[1]==5
 a=sheet(p,2)
 assert list(a[4][506:509])==['AD-Control','AsymAD-Control','AD-AsymAD'] or [str(w).replace('\n','') for w in a[4][506:509]]==['AD-Control','AsymAD-Control','AD-AsymAD']
 info=pd.DataFrame([s.split('.') for s in a[4][18:506]],columns=['study','batch','label'])
 info['dx']=a[3][18:506]
 m=pd.DataFrame([v[1:4] for v in a[5:]],columns=['name','gene','accession'])
 x=pd.DataFrame([v[18:506] for v in a[5:]]).replace({'':np.nan,'NA':np.nan,'#N/A':np.nan,'NaN':np.nan}).astype(float).T
 del a;gc.collect()
 assert x.shape==(488,13541) and info.dx.value_counts().to_dict()=={'AD':182,'AsymAD':200,'Control':106}
 x=x.dropna(axis=1,how='all')
 m=m.loc[x.columns].copy()
 assert m.name.str.partition('|')[0].eq(m.gene).all()
 m['n']=x.count()
 g=x.T.groupby(m.gene,sort=True).mean().T
 assert g.shape==(488,7858)
 assert set(g.columns)&set(mt.index)==set(published.index)
 return published,mt,markers,info,m,x,g
def cell_scores(g,markers):
 out={}
 for c in markers:
  v=g.columns.intersection(markers[c].dropna())
  assert len(v)>2
  out[c]=g[v].mean(axis=1)
 return pd.DataFrame(out)
def design(info,g,markers):
 cov=cell_scores(g,markers)
 s=info.dx.isin(['AsymAD','AD'])
 B=np.column_stack([np.ones(s.sum()),info.dx.eq('AsymAD')[s].astype(float),cov.loc[s]])
 assert np.linalg.matrix_rank(B)==7
 return B,s
def empirical(var,df):
 # Method of moments on the log scale (Smyth, 2004).
 ldf=df/2.
 h=np.log(var)+np.log(ldf)-special.digamma(ldf)
 v=h.var(ddof=1)-special.polygamma(1,ldf).mean()
 d0=2*optimize.brentq(lambda z:special.polygamma(1,z)-v,.001,10000)
 s0=np.exp(h.mean()+special.digamma(d0/2)-np.log(d0/2))
 return float(d0),float(s0)
def linear(B,t):
 # Fit each distinct pattern of measured individuals only once.
 a=t.to_numpy(dtype=float)
 patterns,which=np.unique(np.packbits(np.isfinite(a).T,axis=1),axis=0,return_inverse=True)
 which=np.asarray(which).ravel()
 r=np.empty((a.shape[1],7),dtype=float)
 for i,row in enumerate(patterns):
  ix=np.flatnonzero(which==i)
  pos=np.unpackbits(row)[:len(B)].astype(bool)
  Z=B[pos];Y=a[np.ix_(pos,ix)]
  df=len(Z)-Z.shape[1]
  assert df>=1 and np.linalg.matrix_rank(Z)==Z.shape[1]
  P=np.linalg.pinv(Z);h=np.einsum('ij,ji->i',Z,P)
  fit=P@Y;err=Y-Z@fit
  variance=(err**2).sum(axis=0)/df
  st2=(P[1]@P[1])
  robust=np.linalg.norm(err*(P[1]/(1.-h))[:,None],axis=0)
  pt=2*stats.t.sf(np.abs(fit[1]/robust),df)
  r[ix]=np.column_stack([fit[1],Y.mean(axis=0),np.repeat(df,len(ix)),variance,np.repeat(st2,len(ix)),robust,pt])
 o=pd.DataFrame(r,index=t.columns,columns=['effect','mean','df','variance','unscaled2','seHC3','pHC3'])
 o['qHC3']=stats.false_discovery_control(o.pHC3)
 return o
def bayes(r,d0,s0):
 rr=r.copy();df=r.df+d0
 rr['varpost']=(r.df*r.variance+d0*s0)/df
 rr['tEB']=r.effect/np.sqrt(r.unscaled2*rr.varpost)
 rr['pEB']=2*stats.t.sf(rr.tEB.abs(),df)
 rr['qEB']=stats.false_discovery_control(rr.pEB)
 return rr
def unequal(var,df,tol=2**-13):
 """Weighted log-mean then profile F likelihood for unequal residual degrees
 of freedom. Based on the statistical model in limma 3.64.3, independently
 evaluated here using SciPy's bounded scalar solver and double precision.
 """
 a=df/2.
 meanlog=np.average(np.log(var*a)-special.digamma(a),weights=1/special.polygamma(1,a))
 def prior(y):
  b=y/(1-y)
  return b,np.exp(meanlog+special.digamma(b))
 def target(y):
  b,t=prior(y)
  ll=special.gammaln(a+b)-special.gammaln(b)-a*np.log(t)-(a+b)*np.log1p(a*var/t)
  return -ll.sum()
 opt=optimize.minimize_scalar(target,bounds=(.5,.9998),method='bounded',options={'xatol':tol})
 assert opt.success
 b,t=prior(opt.x)
 return float(2*b),float(t/b)
def verify_stats(r,v,df_est=unequal):
 h=df_est(r.variance.to_numpy(),r.df.to_numpy())
 a=bayes(r,*h);t=a.loc[v.index]
 delta={c:float((v[c]-t[k]).abs().max()) for c,k in [('logFC','effect'),('AveExpr','mean'),('t','tEB'),('P.Value','pEB'),('adj.P.Val','qEB')]}
 return a,dict(df0=h[0],variance0=h[1],maxerror=delta,q_change=int(((v['adj.P.Val']<.05)!=(t.qEB<.05)).sum()))
def accession_bridge(mt,m,r,v):
 a=mt.reset_index()
 ok=~a.UniProt.duplicated(keep=False)&a.UniProt.notna()&a.UniProt.ne('')
 d=a[ok].set_index('UniProt').Symbol
 w=m.copy()
 w['symbol']=w.accession.map(d)
 w['base']=w.accession.str.replace(r'-\d+$','',regex=True).map(d)
 w['published_old']=w.gene.isin(v.index)
 w['published_symbol']=w.symbol.isin(v.index)
 w['base_published']=w.base.isin(v.index)
 w['unambiguous']=(~w.gene.duplicated(keep=False))&(~w.symbol.duplicated(keep=False))&w.symbol.notna()
 w['literal']=w.gene.isin(mt.index)
 w['new_link']=w.symbol.notna()&~w.published_old&~w.published_symbol
 w['new_link_base']=w.base.notna()&~w.published_old&~w.base_published
 w=w.loc[w.published_old|w.base.notna()].copy()
 w=w.join(r,on='gene',validate='many_to_one')
 w['n_group']=w.df.astype(int)+7
 w['MitoCarta']=w.symbol.fillna(w.gene.where(w.published_old))
 text=w.MitoCarta.map(mt['MitoCarta3.0_MitoPathways']).fillna('').astype(str)
 for c in ['I','II','III','IV','V']:w['C'+c]=text.str.contains('C'+c+' subunits',regex=False)
 w['CV_min']=w.CV&~w.MitoCarta.isin(['ATP5IF1','DMAC2L'])
 return w
def count_it(w):
 out={}
 for name,cut in [('all',w.MitoCarta.notna()),('I',w.CI),('II',w.CII),('III',w.CIII),('IV',w.CIV),('V',w.CV),('V_min',w.CV_min)]:
  s=w.loc[cut]
  a=s.loc[s.new_link]
  b=a.loc[a.unambiguous]
  out[name]=dict(mito_unique=int(s.MitoCarta.nunique()),historical=int(s.loc[s.published_old,'gene'].nunique()),linked_by_exact_accession=int(s.symbol.nunique()),added=int(a.symbol.nunique()),single=int(b.symbol.nunique()),single_positive=int(b.effect.gt(0).sum()),single_FDR=int(b.qEB.lt(.05).sum()),single_HC3=int(b.qHC3.lt(.05).sum()))
 return out
def overlap(t,material):
 if sha(material)!=URLS[3][1]:raise ValueError('Check Hurst source version')
 with CalamineWorkbook.from_path(str(material)) as f:
  lines=iter(f.get_sheet_by_index(19).iter_rows());next(lines);h=next(lines)
  ix=[i for i,name in enumerate(h) if re.fullmatch(r'b\d\d\.\d{3}[NC]?',str(name))]
  assert len(ix)==286 and h[7]=='Accession'
  rows=[]
  for row in lines:
   assert isinstance(row[1],bool) and row[2].split('|')[-1]==row[7]
   rows.append((row[7],row[2].split('|')[0],int(row[1]),sum(isinstance(row[i],(float,int)) for i in ix)))
 df=pd.DataFrame(rows,columns=['accession','hurst_name','cutoff19','measured19'])
 assert len(df)==10426 and df.accession.is_unique and df.cutoff19.sum()==7788 and df.measured19.sum()==2159501
 tab=t.merge(df,on='accession',how='left',validate='many_to_one')
 z=tab.loc[tab.symbol.notna()&tab.measured19.notna()]
 assert z.accession.is_unique and z.gene.eq(z.hurst_name).all()
 def pairs(u):
  a=u[u.new_link];b=u[~u.new_link]
  return dict(exact=int(len(u)),added=int(len(a)),empty_added=int(a.measured19.eq(0).sum()),others=int(len(b)),empty_others=int(b.measured19.eq(0).sum()),other_ids=b.loc[b.measured19.eq(0),'accession'].tolist())
 return tab,dict(all_rows=pairs(z),selected=pairs(z[z.cutoff19==1]),single_selected=pairs(z[(z.cutoff19==1)&z.unambiguous]))
def panel(w,g,B,s):
 # Clinical contrast in original SD1 model, same cohort, no missing observations.
 eligible=w[w.MitoCarta.notna()&w.n_group.eq(int(s.sum()))&w.unambiguous]
 tags={}
 for k in ['CI','CII','CIII','CIV','CV','CV_min']:
  ids=sorted(eligible.loc[eligible[k],'gene'].unique())
  assert len(ids)>=1
  tags[k]=ids
 chain=sorted(sum((tags[k] for k in ['CI','CII','CIII','CIV']),[]))
 atp=tags['CV_min']
 vals=g.loc[s];z=pd.DataFrame(index=vals.index)
 z['I_to_IV']=vals[chain].mean(axis=1)
 z['V_min']=vals[atp].mean(axis=1)
 z['I_to_IV_minus_V']=z.I_to_IV-z.V_min
 assert not vals[chain+atp].isna().any().any()
 q=linear(B,z)
 out={}
 for i,a in q.iterrows():
  se=a.seHC3*stats.t.ppf(.975,a.df)
  out[i]=dict(effect=float(a.effect),lo=float(a.effect-se),hi=float(a.effect+se),pHC3=float(a.pHC3))
 return dict(genes=tags,contrasts=out)


def run(p,j,k,hurst=None):
 v,mt,mrk,info,m,x,g=articles(p,j,k)
 B,s=design(info,g,mrk)
 r=linear(B,g.loc[s])
 a,checks=verify_stats(r,v)
 _,old=verify_stats(r,v,empirical)
 out=dict(entries=len(m),donors=len(info),contrasted=int(s.sum()),genes=len(g.columns),MitoCarta=len(mt),direct_intersection=len(set(g)&set(mt.index)),published=len(v),published_significant=int(v['adj.P.Val'].lt(.05).sum()),unequal=checks,moments=old)
 bridge=accession_bridge(mt,m,a,v)
 out['differential']=dict(total=int(a.qEB.lt(.05).sum()),published_up=int((v['adj.P.Val'].lt(.05)&v.logFC.gt(0)).sum()),added_unique_old_gene=int(bridge.loc[bridge.new_link&bridge.qEB.lt(.05),'gene'].nunique()),both_adjusted_clear=int((bridge.new_link&bridge.unambiguous&bridge.qEB.lt(.05)&bridge.qHC3.lt(.05)).sum()))
 out['proteins']=count_it(bridge)
 out['panel']=panel(bridge,g,B,s)
 if hurst is not None:bridge,out['overlap']=overlap(bridge,hurst)
 return out,bridge
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__)
 arg.add_argument('folder',type=Path);arg.add_argument('--download',action='store_true')
 arg.add_argument('--johnson-file',type=Path);arg.add_argument('--output',type=Path);arg.add_argument('--table',type=Path)
 arg.add_argument('--no-hurst',action='store_true')
 opt=arg.parse_args()
 if not __debug__:raise SystemExit('Ejecutar sin -O')
 res,w=run(opt.johnson_file or get(opt.folder,0,opt.download),get(opt.folder,1,opt.download),get(opt.folder,2,opt.download),None if opt.no_hurst else get(opt.folder,3,opt.download))
 txt=json.dumps(res,allow_nan=False,indent=2,ensure_ascii=False)
 if opt.output:opt.output.write_text(txt+'\n',encoding='utf8')
 if opt.table:w.to_csv(opt.table,sep='\t',index=False,float_format='%.13g')
 print(txt)
