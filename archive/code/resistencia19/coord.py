from comun import *
def gen():
 path=D/'literatura'/'ncbiRefSeqSelect.txt.gz'
 url='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqSelect.txt.gz'
 if not path.exists():
  r=requests.get(url,timeout=(20,60));r.raise_for_status()
  assert r.content[:2]==b'\x1f\x8b'
  path.write_bytes(r.content)
 save(pd.DataFrame([{'url':url,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'bytes':path.stat().st_size}]),'fuente_coordenadas')
 q=pd.read_csv(path,sep='\t',header=None)
 q=q.rename(columns={1:'tx',2:'chrom',3:'strand',4:'start',5:'end',12:'gen'})
 h=q[q.chrom.str.match(r'^chr(?:[0-9]{1,2}|X|Y)$')].copy()
 h['tss']=np.where(h.strand=='+',h.start,h.end-1)
 h['length']=h.end-h.start
 h=h.sort_values('length',ascending=False).drop_duplicates('gen')
 h[['gen','tx','chrom','strand','start','end','tss','length']].to_parquet(DATA/'hg38.parquet',index=False)
 print('genes',len(h),h[h.gen.isin(['SST','PVALB','VIP','LHX6'])][['gen','tss','chrom','length']])
if __name__=='__main__':gen()
