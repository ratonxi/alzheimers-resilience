"""Lectura de tres tablas instrumentales. La caché local solo permite reproducir las mediciones."""
from vf_msf_bajar import *
import pandas as pd
def sample_names(b):
 s=re.findall('21323-[0-9]{3}',b)
 assert len(s)==1
 return s[0]
def tot(db,table):
 pages=leaves(db,table,gap=6)
 assert len(pages)==len(set(pages))
 if not set(pages)<=db.sites.keys():raise ValueError((table,'incompleta'))
 edge=db.page(pages[-1])
 k=parts(edge)[1][-1]
 _,p=var(edge,k)
 last,_=var(edge,p)
 return sorted(pages),last
def meta(db,table):
 folder=db.folder
 s=folder/(table+'.huellas.tsv')
 rows=sorted((r['desde'],r['hasta'],r['sha256'])for r in db.used.values())
 with s.open('w',newline='',encoding='UTF8')as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n')
  w.writerow(['inicio','fin','sha256']);w.writerows(rows)
 print(table,len(rows),'segmentos, MB leídos',round(sum((j-i+1)*P for i,j,h in rows)/1e6,2),flush=True)
def extract_psm(db,codes):
 tab='TargetPsms'
 pages,last=tot(db,tab)
 cn=cols(db,tab)
 pos=['PeptideID','SpectrumFileId','FirstScan','PercentIsolationInterference','PsmAmbiguity','MatchConfidence','Rank','SearchEngineRank','ConcatenatedRank','Charge','MassOverCharge','DeltaMassInPPM','XCorr','PercolatorqValue','PercolatorPEP']
 p=[cn.index(a)for a in pos]
 assert cn[40]=='SpectrumFileName'and cn[14]=='Sequence'and p[-2]==49
 assert len(cn)==52 and len(codes)==4268
 out=[];counts=Counter();runs={};nlong=0
 seen=np.zeros(last+1,dtype=np.bool_)
 for pp in pages:
  rr=list(db.rows([pp],overflow=False))
  for k,r in rr:
   if len(r)==2 and r[0]=='LARGO':
    nlong+=1
    r=next(v for j,v in db.rows([pp]) if j==k)
   assert not seen[k] and r[1]>0
   seen[k]=True
   assert 49<=len(r)<=52
   r=r+(None,)*(len(cn)-len(r))
   code=codes.get(r[14])
   good=r[49]is not None and r[49]<=.01
   counts['todo']+=1
   counts['q']+=int(good)
   if good or code is not None:
    if r[40]not in runs:runs[r[40]]=sample_names(r[40])
    out.append([code if code is not None else -1,runs[r[40]]]+[r[i]for i in p])
 assert len(set(runs.values()))==6
 tb=pd.DataFrame(out,columns=['fila','corrida']+pos)
 assert tb.PeptideID.is_unique
 print('PSMs',counts,'largos',nlong,'huecos',last-counts['todo'],'corridas',tb.corrida.nunique(),flush=True)
 print('selección q <= .01 por rango',tb[tb.PercolatorqValue<=.01].groupby(['Rank','MatchConfidence']).size().head(8).to_dict(),flush=True)
 return tb,dict(lote=db.lote,total=counts['todo'],q=counts['q'],procesados=len(tb),en_hoja=int(tb.fila.ge(0).sum()),largos=nlong,huecos=last-counts['todo'])
def run_psms(k,root,src):
 from vf_pep_persona import loadq
 m,x,f,a,b=loadq(src)
 codes={s:i for i,s in enumerate(f.secuencia)}
 db=DB(k,root,first=512)
 print('PSM lote',k,flush=True)
 tb,info=extract_psm(db,codes)
 meta(db,'TargetPsms')
 tb.to_parquet(db.folder/'psm.parquet',index=False)
 (db.folder/'psm.json').write_text(json.dumps(info),encoding='UTF8')
 return info
if __name__=='__main__':
 from origenes import C,F,A
 import sys
 for k in sys.argv[1:]:run_psms(int(k),C/'msf_21323',[F,A/'literatura'])
