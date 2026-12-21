from vf_msf_extraer import *
def quan(db):
 tab='QuanSpectrumInfo'
 pages,last=tot(db,tab)
 cn=cols(db,tab)
 pos=['SpectrumID','SpectrumFileID','FirstScan','LastScan','PercentIsolationInterference','RetentionTime','Charge','MassOverCharge','OriginalPrecursorMass','Intensity','PeptideMatchesCount','IonInjectTime']
 p=[cn.index(a)for a in pos]
 assert cn[26]=='SpectrumFileName'and p[0]==1
 assert len(cn)==30
 runs={};seen=np.zeros(last+1,dtype=bool);rows=[]
 for k,r in db.rows(pages):
  assert not seen[k] and r[15]==2
  seen[k]=True
  if r[26]not in runs:runs[r[26]]=sample_names(r[26])
  rows.append([runs[r[26]]]+[r[i]for i in p])
 tb=pd.DataFrame(rows,columns=['corrida']+pos)
 assert tb.SpectrumID.is_unique and tb.SpectrumFileID.nunique()==tb.corrida.nunique()==6
 assert (tb.FirstScan==tb.LastScan).all() and not tb.duplicated(['corrida','FirstScan']).any()
 print('Espectros',len(tb),last,'lote',db.lote,flush=True)
 meta(db,tab)
 return tb.sort_values('SpectrumID').reset_index(drop=True)
def reporters(db,t):
 tab='ReporterQuanResults'
 pages,last=tot(db,tab)
 cn=cols(db,tab)
 assert cn==['WorkflowID','QuanResultID','QuanChannelID','Mass','Height','FileID']
 q=t.SpectrumID.to_numpy(int)
 assert q.max()-q.min()<5*len(q)
 ids=np.full(q.max()+1,-1,int)
 ids[q]=np.arange(len(q))
 files=t.SpectrumFileID.values
 h=np.full((len(q),18),-1.,dtype=np.float64)
 m=np.zeros((len(q),18))
 seen=np.zeros(last+1,bool)
 for k,r in db.rows(pages):
  _,spec,ch,mass,y,fil=r
  ix=ids[spec];j=ch-1
  assert ix>=0 and 0<=j<18 and files[ix]==fil
  assert not seen[k]and h[ix,j]<0
  seen[k]=True
  assert y>=0 and mass>=0
  h[ix,j]=y;m[ix,j]=mass
 valid=(h>=0).sum(axis=1)
 print('Canales por espectro',dict(Counter(valid.tolist())),flush=True)
 assert set(valid.tolist())<={0,18}and valid.sum()==seen.sum()==last
 h[valid==0]=np.nan
 assert not np.any((h>0)&(m<=0))
 print('Reporteros',int(seen.sum()),'con altura',int((h>0).sum()),'lote',db.lote,flush=True)
 meta(db,tab)
 return h,m
def run_q(k,folder):
 db=DB(k,folder,first=512)
 file=db.folder/'espectros.parquet'
 if not file.exists():
  t=quan(db)
  t.to_parquet(file,index=False)
 else:t=pd.read_parquet(file)
 db.used={};db.data.cache_clear()
 h,m=reporters(db,t)
 z=[]
 for j in range(18):
  g=m[:,j]>0
  p=m[g,j]
  z.append(dict(lote=k,canal=j+1,espectros=len(t),sin_informacion=np.isnan(h[:,j]).sum(),positivos=int((h[:,j]>0).sum()),con_masa=int(g.sum()),masa_mediana=np.median(p),masa_min=p.min(),masa_max=p.max()))
 z=pd.DataFrame(z)
 assert z.masa_mediana.is_monotonic_increasing and z.masa_mediana.is_unique
 print(z[['canal','masa_mediana']].masa_mediana.to_numpy().round(5),flush=True)
 z.to_csv(db.folder/'masas.tsv',sep='\t',index=False)
 np.save(db.folder/'altura.npy',h,allow_pickle=False)
 return t,h,z
if __name__=='__main__':
 from origenes import C
 import sys
 for p in sys.argv[1:]:run_q(int(p),C/'msf_21323')
